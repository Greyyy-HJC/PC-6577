"""Extract Table 7, Tables A.11-12 of arXiv:2607.23945v1."""

import json
import re
import sys
import tarfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen

import numpy as np

HERE = Path(__file__).resolve().parent
source = json.loads((HERE.parent / "experiment" / "besiii.json").read_text())["source"]
raw = (
    Path(sys.argv[1]).read_bytes()
    if len(sys.argv) > 1
    else urlopen(source["url"], timeout=60).read()
)
with tarfile.open(fileobj=BytesIO(raw)) as a:
    tex = a.extractfile(source["member"]).read()
assert sha256(tex).hexdigest() == source["tex_sha256"]


def lines(label):
    return (
        tex.decode().split(r"\label{tab:" + label + "}")[1].split(r"\end{tabular}")[0].splitlines()
    )


def numbers(row):
    return [float(v) for v in re.findall(r"-?\d+\.\d+", row)]


def matrices(label):
    rows = [numbers(r) for r in lines(label) if "1.000" in r]
    assert len(rows) == 20
    out = np.empty((4, 10, 10))
    for r, row in enumerate(rows):
        i = r % 10
        assert len(row) == 2 * (10 - i)
        for col, block in enumerate(np.split(np.array(row), 2)):
            assert block[0] == 1
            M = out[2 * (r // 10) + col]
            M[i, i:] = M[i:, i] = block
    return out


rows = [numbers(r.split("&", 1)[1]) for r in lines("forbackasy") if r"\pm" in r]
y = np.array(rows).reshape(2, 10, 2, 3).transpose(0, 2, 1, 3).reshape(4, 10, 3)
assert np.allclose(y[:, 0, 0], [-0.01, -0.102, 0.005, -0.112])
data = dict(
    source=source,
    fields=["A_FB", "stat", "sys"],
    order=["D0e", "D0mu", "D+e", "D+mu"],
    table7=y,
    stat=matrices("afbstatmatrix"),
    syst=matrices("afbsysmatrix"),
)
out = json.dumps(data, default=lambda v: v.tolist(), indent=1)
out = re.sub(r"\[\s*(-?\d[\-\d.,\s]*)\]", lambda m: "[" + " ".join(m[1].split()) + "]", out)
(HERE / "afb.json").write_text(out + "\n")
