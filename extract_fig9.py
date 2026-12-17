"""Read ETMC Fig. 9 geometry from the two arXiv source PDFs, without rasterization."""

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
    "plus": "cb24051b015d02d9dad0cb03cb280e4b6f148dbb6e706fea1cd663cd7d556948",
    "zero": "8b380aeafc51a26df092ef2d46a382fc2822159fe49056ff5ef2e6e69aa88871",
}


def bands(pdf, tag):
    assert hashlib.sha256(pdf).hexdigest() == HASHES[tag]
    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        paths = doc[0].get_drawings()
    # Each short tick on opposite edges occurs twice. Match all labelled ticks.
    rects = [p["rect"] for p in paths]
    xs = sorted({r.x0 for r in rects if r.width < 1e-5 and 11.8 < r.height < 12})
    ys = sorted(
        {r.y0 for r in rects if r.height < 1e-5 and 11.8 < r.width < 12}, reverse=True
    )
    assert len(xs) == 7 and len(ys) == (5 if tag == "plus" else 9)
    xtick = np.arange(7) / 2
    ytick = 0.5 + np.arange(len(ys)) * (0.5 if tag == "plus" else 0.1)
    px, py = np.polyfit(xs, xtick, 1), np.polyfit(ys, ytick, 1)
    assert np.max(abs(np.polyval(px, xs) - xtick)) < 1e-5
    assert np.max(abs(np.polyval(py, ys) - ytick)) < 1e-5
    # D -> K polygons end near 1.88. Only D -> pi polygons span 3 GeV^2.
    selected = [
        p
        for p in paths
        if p["type"] == "s" and len(p["items"]) == 99 and p["rect"].width > 500
    ]
    assert (
        len(selected) == 2
        and selected[0]["dashes"].startswith("[]")
        and "5 3" in selected[1]["dashes"]
    )
    result = []
    for p in selected:
        assert all(item[0] == "l" for item in p["items"])
        points = np.asarray(
            [tuple(p["items"][0][1])] + [tuple(t[2]) for t in p["items"]]
        )
        x = np.polyval(px, points[:, 0])
        y = np.polyval(py, points[:, 1])
        grid = np.linspace(0, 3, 50)
        assert np.max(abs(x - np.r_[grid, grid[::-1]])) < 1e-5
        hi, lo = y[:50], y[50:][::-1]
        assert np.all(hi > lo)
        result.extend([(hi + lo) / 2, (hi - lo) / 2])
    return result


def main():
    raw = (
        Path(sys.argv[1]).read_bytes()
        if len(sys.argv) > 1
        else urllib.request.urlopen(
            "https://arxiv.org/src/1706.03017v4", timeout=90
        ).read()
    )
    cols = [np.linspace(0, 3, 50)]
    labels = ["q2_GeV2"]
    with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
        for tag in HASHES:
            pdf = archive.extractfile(f"confronto_f{tag}.pdf").read()
            cols.extend(bands(pdf, tag))
            labels.extend(
                f"f{tag}_{method}_{val}"
                for method in ("full", "rest")
                for val in ("mid", "halfwidth")
            )
    with (ROOT / "fig9.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(labels)
        writer.writerows([[f"{v:.8f}" for v in row] for row in zip(*cols)])


if __name__ == "__main__":
    main()
