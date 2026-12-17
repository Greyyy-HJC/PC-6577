"""Extract the D→π ratio points and fit bands from arXiv:2212.12648v2."""

import hashlib
import io
import json
import sys
import tarfile
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np
import pymupdf

HERE = Path(__file__).resolve().parent
CHECKS = {
    "S": (
        "a87129eb7a333ec8f7a5b2e7ac6d5e223b5791262ff184ab59cbfb555db29d92",
        "da9f8fc53886c05f29e1330ed5d5c5fd2860d471ab27d5832ae122a09955e556",
    ),
    "V4": (
        "270c30e0a9b36b2149bbde99e4b5bbe055f5df2eb2d97c74f2e0ea98b9d6998e",
        "3d939e9cd089a1a58b1811433aba7de0d54ae61c0998c850c03bec8a10dbb98e",
    ),
    "Vi": (
        "599d55c20a02c6dbc8064adfe32814a723c281ed52553f284a53e217a543c45b",
        "87b610eb05b31918155e7e75a8c7484e9a80ce7dbdf566f45bff346c2dae1cb9",
    ),
}
# Data ordered by legend. The n^2=0 trace is absent in the spatial panel.
T_LIST = (12, 13, 14, 16, 17)


def scan(pdf, tag, momentum):
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        paths = doc[0].get_drawings()
        words = doc[0].get_text("words")
    # Tick marks, with horizontal labels offset by a small font-dependent amount.
    x0 = paths[0]["rect"].x0
    yticks = [
        d["rect"].y0
        for d in paths
        if d["type"] == "fs"
        and d["rect"].height < 0.001
        and abs(d["rect"].width - 4.8) < 0.001
        and abs(d["rect"].x1 - x0) < 0.001
    ]
    labels = [
        float(
            min(
                (w for w in words if w[2] < x0 and w[4].replace(".", "").isdigit()),
                key=lambda w: abs((w[3] + w[1]) / 2 - y),
            )[4]
        )
        for y in yticks
    ]
    scale, offset = np.polyfit(yticks, labels, 1)
    np.testing.assert_allclose(scale * np.array(yticks) + offset, labels, atol=1.0e-6)
    assert scale < 0
    data = defaultdict(lambda: [[], []])
    for d in paths:
        r = d["rect"]
        if (
            d["type"] == "s"
            and d["color"]
            and len(set(d["color"])) > 1
            and r.width < 0.001
        ):
            data[d["color"]][int(r.x0 > 300)].append(
                (r.x0, scale * (r.y0 + r.y1) / 2 + offset, -scale * r.height / 2)
            )
    series = []
    for left, right in data.values():

        def decode(rows):
            n = len(rows) // 2
            centers, bars = np.array(rows[:n]), np.array(rows[n:])
            np.testing.assert_allclose(centers[:, :2], bars[:, :2], atol=1.0e-5)
            assert np.all(bars[:, 2] > 0)
            if n > 1:
                np.testing.assert_allclose(
                    np.diff(centers[:, 0]), np.diff(centers[:, 0])[0], atol=5.0e-5
                )
            return bars[:, 1:]

        trace = decode(left)
        marker = decode(right)[0]
        if not momentum:
            np.testing.assert_allclose(
                trace[np.argmax(trace[:, 0])], marker, atol=2.0e-6
            )
        series.append((trace, marker, right[0][0]))
    if momentum:
        series.sort(key=lambda x: x[2])
        idx = 0 if tag == "Vi" else 1
        return series[idx][:2]
    bands = [
        d["rect"] for d in paths if d["fill_opacity"] == 0.25 and d["rect"].width > 200
    ]
    assert len(bands) == 2
    b = bands[0]
    band = np.array([scale * (b.y0 + b.y1) / 2 + offset, -scale * b.height / 2])
    assert [len(v[0]) for v in series] == list(T_LIST)
    np.testing.assert_allclose(
        np.polyval(
            np.polyfit(1 / np.array(T_LIST), [v[-1] for v in series], 1),
            1 / np.array(T_LIST),
        ),
        [v[-1] for v in series],
        atol=1.0e-4,
    )
    return {str(t): s[0] for t, s in zip(T_LIST, series)}, band


def run():
    if len(sys.argv) > 1:
        raw = Path(sys.argv[1]).read_bytes()
    else:
        with urllib.request.urlopen(
            "https://arxiv.org/src/2212.12648v2", timeout=60
        ) as f:
            raw = f.read()
    out = {}
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as t:
        for tag, expected in CHECKS.items():
            panels = []
            for name, digest in zip(["tsnk", "momentum"], expected):
                (member,) = [
                    m
                    for m in t.getmembers()
                    if m.name.endswith(f"/Figures/Rbar/d2pi_{tag}_rbar_vs_{name}.pdf")
                ]
                raw = t.extractfile(member).read()
                assert hashlib.sha256(raw).hexdigest() == digest
                panels.append(scan(raw, tag, name == "momentum"))
            (traces, band), (fixed, posterior) = panels
            np.testing.assert_allclose(traces["17"], fixed, atol=1.0e-6)
            np.testing.assert_allclose(band, posterior, atol=1.0e-6)
            out[tag] = {
                "band": band.round(7).tolist(),
                "traces": {k: v.round(7).tolist() for k, v in traces.items()},
            }
            print(
                tag,
                "posterior",
                band,
                "validated right-panel maxima, T=17 trace and posterior",
            )
    (HERE / "ratios.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    run()
