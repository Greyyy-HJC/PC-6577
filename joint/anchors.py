"""Put the experimental reconstruction and lattice ratios on one grid."""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from lattice import LE, LF, E, F, basis, etmc


def lattice(s, params, L, fn):
    def value(x):
        return fn(s, x)[0] / x[0]

    grad = np.array([np.imag(value(params + 1.0e-20j * v)) / 1.0e-20 for v in L.T])
    return value(params), np.linalg.norm(grad)


def main():
    data = np.genfromtxt(
        HERE.parent / "reconstruction" / "band.csv", delimiter=",", names=True
    )
    with (HERE / "anchors.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            [
                "s_GeV2",
                "BESIII_ref",
                "BESIII_conditional_sd",
                "sensitivity_low",
                "sensitivity_high",
                "ETMC",
                "ETMC_sd",
                "FNAL_MILC",
                "FNAL_MILC_sd",
            ]
        )
        for s in [0.9, 1.8, 2.4, 2.7]:
            (row,) = data[np.isclose(data["q2"], s)]
            values = [
                s,
                *[
                    row[k]
                    for k in ("vector_ref", "vector_sd", "vector_low", "vector_high")
                ],
                *lattice(s, E, LE, etmc),
                *lattice(s, F, LF, lambda s, p: basis(s)[1] @ p),
            ]
            out.writerow([f"{x:.10g}" for x in values])
            print(np.round(values, 5))


if __name__ == "__main__":
    main()
