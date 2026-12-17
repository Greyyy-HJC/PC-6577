"""Conditional test of excited-state sensitivity using the three ETMC Fig. 1 panels."""

import csv
import hashlib
import io
import json
import sys
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent
A = 0.0619
HBARC = 0.1973269804
NAMES = ["scalar", "temporal", "spatial"]


def extract(archive):
    import pymupdf

    with tarfile.open(fileobj=io.BytesIO(archive)) as ar:
        raw = ar.extractfile("plateau.pdf").read()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "7a0f4d2c1aafe28d09d84625c5bf5f0af5c6f904f4c479d6c4682483873acf4b"
    )
    with pymupdf.open(stream=raw, filetype="pdf") as doc:
        assert doc[0].rotation == 90
        d = doc[0].get_drawings()
    # PDF user space is rotated. The horizontal segments are the two halves
    # of the vertical error bars in the rendered figure. Use major tick positions.
    out = [np.arange(7, 20)]
    for start, ticks, labels, red in [
        (1, [140, 142, 144], [1.9, 2, 2.1], 81),
        (147, [285, 287, 289, 291], [0.625, 0.65, 0.675, 0.70], 224),
        (294, [431, 433, 435], [-0.05, -0.04, -0.03], 372),
    ]:
        xp = [d[i]["rect"].x0 for i in ticks]
        coeff = np.polyfit(xp, labels, 1)
        assert np.max(abs(np.polyval(coeff, xp) - labels)) < 3e-5
        values, err = [], []
        for j in range(start, start + 52, 4):
            left, right = (d[i]["rect"] for i in (j, j + 2))
            assert abs(left.x1 - right.x0) < 0.002 and abs(left.y0 - right.y0) < 0.002
            assert abs(left.y0 - (611.75 - 48.904 * (j - start) / 4)) < 0.1
            assert abs(left.width - right.width) < 0.14
            values.append(np.polyval(coeff, left.x1))
            err.append(abs(coeff[0]) * (left.width + right.width) / 2)
        assert d[red]["color"] == (1, 0, 0)
        fitted = np.polyval(coeff, d[red]["rect"].x0)
        out.extend([values, err, np.repeat(fitted, 13)])
    with (ROOT / "plateau.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ["t_over_a"]
            + [n + "_" + k for n in NAMES for k in ["value", "error", "red_fit"]]
        )
        w.writerows([[f"{x:.9g}" for x in row] for row in zip(*out)])


def bounds(y, e, plateau, gap, k=6):
    # Magnitudes y = G + A cosh(gap * a * |t/a - 13| / hbar c).
    cosh = np.cosh(gap * A * np.arange(k + 1) / HBARC)
    h = np.c_[np.ones(k + 1), cosh]
    y, e = y[: k + 1], e[: k + 1]
    mat = np.vstack([h, -h])
    rhs = np.r_[y + e, -y + e]
    extremizers = []
    for sign in (1, -1):
        fit = linprog(
            [sign, 0],
            A_ub=mat,
            b_ub=rhs,
            bounds=[(0, None), (None, None)],
            method="highs",
        )
        if not fit.success:
            return None
        g, b = fit.x
        assert np.max(np.abs((h @ fit.x - y) / e)) < 1 + 1e-7
        extremizers.append([g, b, g / plateau - 1])
    return extremizers


def main():
    if len(sys.argv) > 1:
        raw = (
            urllib.request.urlopen(
                "https://arxiv.org/src/1706.03017v4", timeout=90
            ).read()
            if sys.argv[1] == "--download"
            else Path(sys.argv[1]).read_bytes()
        )
        extract(raw)
    arr = np.loadtxt(ROOT / "plateau.csv", delimiter=",", skiprows=1)
    np.testing.assert_allclose(arr[:, 1:], arr[::-1, 1:], atol=3e-6)
    report = {}
    for i, name in enumerate(NAMES):
        y, e, red = np.abs(arr[6:, 1 + i * 3 : 4 + i * 3].T)
        report[name] = {
            "midpoint": y[0],
            "plateau": red[0],
            "fraction_drop_k2": 1 - y[2] / y[0],
            "fraction_drop_k6": 1 - y[6] / y[0],
        }
        for k in [2, 4, 6]:
            report[name][f"k{k}"] = {
                str(gap): bounds(y, e, red[0], gap, k)
                for gap in [0.25, 0.4, 0.55, 0.7, 0.85, 1.0, 1.2, 1.5]
            }
    (ROOT / "plateau.json").write_text(json.dumps(report, indent=2) + "\n")
    for name, r in report.items():
        print(
            name,
            "midpoint, plateau, drops at 2a and 6a",
            *[round(x, 5) for x in list(r.values())[:4]],
        )
        print("G/plateau-1 ranges at fixed gaps, full figure")
        for gap, v in r["k6"].items():
            print(gap, None if v is None else [round(x[2], 4) for x in v])


if __name__ == "__main__":
    main()
