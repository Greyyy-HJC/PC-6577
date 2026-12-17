"""Optional extraction of ETMC D-to-pi Fig. 2/6/7 vector graphics."""

import csv
import hashlib
import io
import sys
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import pymupdf

ROOT = Path(__file__).resolve().parent
HASHES = {
    "fplusDpi_no_corrected_vs_q2_A60_24.pdf": "357c477e71a0a0f3bc4fb07f3bdd971a47eca89135b4f9b91cae0d63049a4f80",
    "fplusDpi_corrected_vs_q2_A60_24.pdf": "9c1f34fbffc618b095fb5d57bfc8b5d8c246da8a879de7aee121b7f9b2952498",
    "fzeroDpi_no_corrected_vs_q2_A60_24.pdf": "762f9faeeccf56550cad4a6f905f92b5a8baa1c88d0168116e717f87559a0e42",
    "fzeroDpi_corrected_vs_q2_A60_24.pdf": "1e497fd1f992101b8fb2bb79ecf9a1916131a7984cf8191f81725af90d9bbf93",
    "fzero_corrected_vs_no_corrected_D30_48_Dpi_D_at_rest.pdf": "8c9e03e18bb363edaff458deb25c54b52dec870d4bb806e9ca91e0e3007c9ece",
}
# Pion momentum magnitudes in the A60.24 legends, in MeV.
COLORS = {(0, 0, 0): 656, (1, 0, 0): 353, (0, 1, 0): 151, (0, 0, 1): 0, (1, 0, 1): None}


def points(file, pdf):
    assert hashlib.sha256(pdf).hexdigest() == HASHES[file]
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        page = doc[0]
        paths = page.get_drawings()
        rects = [d["rect"] * page.rotation_matrix for d in paths]
    # All data precede the box. Use every major tick on the box, omitting the
    # shorter minor ticks. The x axis is in steps of 0.5 GeV^2 in all panels.
    cut = next(i for i, r in enumerate(rects) if r.width > 500 and r.height < 0.01)
    axes = rects[cut:]
    xs = sorted(
        {round(r.x0, 4) for r in axes if 12.22 < r.height < 12.26 and r.width < 0.001}
    )
    ys = sorted(
        {round(r.y0, 4) for r in axes if 12.22 < r.width < 12.26 and r.height < 0.001},
        reverse=True,
    )
    y0, dy, ny = (
        (0.6, 0.2, 7)
        if "plus" in file
        else (0.6, 0.1, 6)
        if "D30" in file
        else (0.5, 0.1, 8)
    )
    assert len(xs) == 6 and len(ys) == ny
    xval = np.arange(6) * 0.5
    yval = np.arange(ny) * dy + y0
    xx, yy = np.polyfit(xs, xval, 1), np.polyfit(ys, yval, 1)
    assert max(abs(np.polyval(xx, xs) - xval)) < 0.00025
    assert max(abs(np.polyval(yy, ys) - yval)) < 0.0001
    # Vertical upper half, horizontal cap, vertical lower half, horizontal
    # cap. Their common joint avoids marker-centroid offsets for triangles.
    bars = []
    for n, r in enumerate(rects[:cut]):
        if r.width > 0.01 or r.height < 0.08 or paths[n]["type"] != "s":
            continue
        r2 = rects[n + 2]
        if (
            r2.height < 0.1
            or r2.width > 0.01
            or abs(r2.x0 - r.x0) > 0.001
            or abs(r2.y0 - r.y1) > 0.001
        ):
            continue
        assert abs(r.height - r2.height) < 0.07
        assert all(abs(rects[i].width - 12.24) < 0.01 for i in [n + 1, n + 3])
        p = COLORS[tuple(map(round, paths[n]["color"]))]
        x = np.polyval(xx, r.x0)
        y = np.polyval(yy, r.y1)
        err = (r2.y1 - r.y0) * abs(yy[0]) / 2
        if "D30" in file:
            assert (paths[n + 4]["fill"] is not None) == (len(bars) < 4)
        row = (p, round(float(x), 6), round(float(y), 6), round(float(err), 6))
        if row not in bars:
            bars.append(row)  # duplicated p_D -> -p_D at p_pi=0
    return bars


def read(source):
    data = {}
    with tarfile.open(fileobj=io.BytesIO(source)) as archive:
        for file in HASHES:
            (member,) = [
                m for m in archive if m.isfile() and m.name.removeprefix("./") == file
            ]
            data[file] = points(file, archive.extractfile(member).read())
    rows = []
    for ff in ["plus", "zero"]:
        before, after = [
            data[f"f{ff}Dpi_{prefix}corrected_vs_q2_A60_24.pdf"]
            for prefix in ["no_", ""]
        ]
        assert len(before) == len(after) == (23 if ff == "plus" else 25)
        for (p, x, y, e), (p2, x2, y2, e2) in zip(before, after):
            assert p == p2 and abs(x - x2) < 0.00001
            rows.append(["A60.24", ff, p, x, y, e, y2, e2])
    # Fig. 7 has filled (after) markers first and open (before) last.
    d30 = data[next(name for name in HASHES if "D30" in name)]
    assert len(d30) == 8
    for p, (_, x, y, e), (_, x2, y2, e2) in zip([661, 356, 153, 0], d30[4:], d30[:4]):
        assert abs(x - x2) < 0.00001
        rows.append(["D30.48", "zero", p, x, y, e, y2, e2])
    return rows


if __name__ == "__main__":
    source = (
        Path(sys.argv[1]).read_bytes()
        if len(sys.argv) > 1
        else urllib.request.urlopen(
            "https://arxiv.org/src/1706.03017v4", timeout=90
        ).read()
    )
    rows = read(source)
    with (ROOT / "paired.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "ensemble",
                "form",
                "p_pi_MeV",
                "s_GeV2",
                "before",
                "err_before",
                "after",
                "err_after",
            ]
        )
        writer.writerows(rows)
