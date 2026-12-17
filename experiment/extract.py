"""Extract BESIII's numerical tables from arXiv:2607.23945v1, without unpacking the archive."""

import json
import re
import sys
import tarfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen

import numpy as np

URL = "https://arxiv.org/src/2607.23945v1"
MEMBER = "PRD_BESIII_draft_D0_Dp_pilnu_v3.0.tex"
HERE = Path(__file__).resolve().parent


def tab(label):
    return tex.split(r"\label{" + label + "}")[1].split(r"\end{tabular}")[0].splitlines()


def numbers(line, decimals):
    return [float(v) for v in re.findall(r"-?\d+\.\d{" + str(decimals) + "}", line)]


def matrix(rows):
    n = len(rows)
    a = np.eye(n)
    for i, row in enumerate(rows):
        assert len(row) == n - i and row[0] == 1
        a[i, i:] = a[i:, i] = row
    return a


def joint(name):
    rows = [numbers(line, 3) for line in tab(name) if "1.000" in line]
    assert len(rows) == 40
    return matrix(rows)


def blocks(name):
    rows = [numbers(line, 3) for line in tab(name) if "1.000" in line]
    assert len(rows) == 20
    return np.stack(
        [
            matrix([np.split(np.array(row), 2)[i] for row in rows[j : j + 10]])
            for j in (0, 10)
            for i in (0, 1)
        ]
    )


def extract():
    # Table 5, [D0 e, D0 mu, D+ e, D+ mu] x bins x 6 fields.
    rows = [line.split("&")[1:] for line in tab("tab:decayrate") if r"\pm" in line]
    vals = [[float(re.search(r"\d+\.?\d*", field).group()) for field in row] for row in rows]
    rates = np.array(vals).reshape(2, 10, 2, 6).transpose(0, 2, 1, 3).reshape(4, 10, 6)
    # A.1, efficiency in percent. One row for each reconstructed bin.
    eff = [numbers(line, 2) for line in tab("tab:pdweffmatrix") if line.lstrip()[0:1].isdigit()]
    eff = np.array(eff).reshape(2, 10, 2, 10).transpose(0, 2, 1, 3).reshape(4, 10, 10)
    # A.3 puts D0 e and D+ e on the same row.
    syst = [numbers(line, 2) for line in tab("tab:sysff") if line.strip().startswith("Total")]
    syst = np.array(syst).reshape(2, 2, 10).transpose(1, 0, 2).reshape(4, 10)
    data = {
        "mode_order": ["D0e", "D0mu", "D+e", "D+mu"],
        "fields": ["N_DT", "err_DT", "N_produced", "err_produced", "rate_ns-1", "err_stat_ns-1"],
        "table5": rates,
        "eff_percent": eff,
        "stat_single": blocks("tab:pdwstatmatrix"),
        "syst_percent": syst,
        "syst_single": blocks("tab:pdwsysmatrix"),
        "stat_joint": joint("table:statcovellnu"),
        "syst_joint": joint("table:systcovellnu"),
    }
    data["source"] = {"url": URL, "member": MEMBER, "tex_sha256": sha256(raw).hexdigest()}
    out = json.dumps(data, default=lambda a: a.tolist(), indent=1)
    # Keep one line per row of the numerical tables.
    out = re.sub(r"\[\s*(-?\d[\-\d.,\s]*)\]", lambda m: "[" + " ".join(m[1].split()) + "]", out)
    (HERE / "besiii.json").write_text(out + "\n")


if __name__ == "__main__":
    archive = (
        Path(sys.argv[1]).read_bytes() if len(sys.argv) > 1 else urlopen(URL, timeout=60).read()
    )
    with tarfile.open(fileobj=BytesIO(archive)) as f:
        raw = f.extractfile(MEMBER).read()
    tex = raw.decode()
    extract()
