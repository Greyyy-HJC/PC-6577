"""Cross-check BESIII printed covariance blocks against unfolding of observed yields."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "besiii.json").read_text())
DT, S_DT, PROD, S_PROD, Y, S_Y = np.array(DATA["table5"]).transpose(2, 0, 1)
S_SYST = Y * np.array(DATA["syst_percent"]) / 100
STAT = np.array(DATA["stat_joint"])
SYST = np.array(DATA["syst_joint"])
EFF = np.array(DATA["eff_percent"]) / 100
UNFOLD = np.linalg.inv(EFF)
TRANSFORM = UNFOLD * S_DT[:, None, :]
UNFOLDED_COV = TRANSFORM @ TRANSFORM.transpose(0, 2, 1)


def corr(cov):
    sd = np.sqrt(np.diagonal(cov, axis1=-2, axis2=-1))
    return cov / sd[..., None, :] / sd[..., :, None]


def block(matrix, i):
    return matrix[10 * i : 10 * i + 10, 10 * i : 10 * i + 10]


if __name__ == "__main__":
    for i, mode in enumerate(DATA["mode_order"]):
        print(mode)
        stat_rebuilt = corr(UNFOLDED_COV[i])
        print(
            " max |reconstructed Nprod - reported|, max |reconstructed err - reported|",
            np.max(abs(UNFOLD[i] @ DT[i] - PROD[i])),
            np.max(abs(np.sqrt(UNFOLDED_COV[i].diagonal()) - S_PROD[i])),
        )
        print(
            " max |unfolded statistical correlation - A.2| per A.2 mode",
            np.max(abs(stat_rebuilt - np.array(DATA["stat_single"])), axis=(1, 2)),
        )
        print(
            " max |unfolded statistical correlation - A.5|",
            np.max(abs(stat_rebuilt - block(STAT, i))),
        )
        print(" max |A.4 - A.6|", np.max(abs(np.array(DATA["syst_single"])[i] - block(SYST, i))))
        print(
            " max syst correlation, min eigenvalue",
            block(SYST, i).max(),
            np.linalg.eigvalsh(block(SYST, i)).min(),
        )
