"""Direction and size of finite-time effects in the FNAL/MILC D→π ratios."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from lattice import M, diagnostics, m

RAW = json.loads((HERE / "ratios.json").read_text())
A = 0.17177 / 1.4168  # fm, Tables X and I
P = 2 * np.pi * 0.1973269804 / (48 * A)
S = M * M + m * m - 2 * M * np.sqrt(m * m + P * P)
TS = (12, 13, 14, 16, 17)


def read(tag, t, u):
    assert 0 < t < t + u
    return np.array(RAW[tag]["traces"][str(t + u)][t])


def boxrat(numer, denom, h=0):
    """Exact ratio extrema for positive factors in independent *intervals*."""

    def value(h):
        num = np.prod([v + h * e for v, e in numer])
        den = np.prod([v - h * e for v, e in denom])
        return num / den

    assert min(v - h * e for v, e in numer + denom) > 0
    return [value(-h), value(h)]


def cross(a, b):
    """Bounds on Q(a)/Q(b) using four distinct plotted marginals."""
    numer = [read("Vi", *a), read("S", *b)]
    denom = [read("S", *a), read("Vi", *b)]

    def difference(h):
        return np.prod([v - h * e for v, e in numer]) - np.prod(
            [v + h * e for v, e in denom]
        )

    d = boxrat(numer, denom)[0]
    if d < 1:
        numer, denom = denom, numer
    max_h = min(v / e for v, e in numer)
    threshold = brentq(difference, 0, max_h)
    if d < 1:
        numer, denom = denom, numer
    return {
        "ratio": d,
        "one": boxrat(numer, denom, 1),
        "two": boxrat(numer, denom, 2),
        "h_to_equal": threshold,
    }


def side(t, u, k):
    base = (t, u)
    heavy = (t, u + k)
    light = (t + k, u)
    return {
        "t": t,
        "u": u,
        "k": k,
        "T": t + u,
        "D": cross(heavy, base),
        "pi": cross(light, base),
        "side": cross(heavy, light),
    }


def symmetric(n):
    a, b = n // 2, (n + 1) // 2
    # Each leg of the averaged correlator carries its nominal time label.
    # At even T the single midpoint occurs twice (no precision gain).
    return ([read("Vi", a, b), read("Vi", b, a)], [read("S", a, b), read("S", b, a)])


def midpoint(n):
    v, s = symmetric(n)
    v0, s0 = symmetric(13)
    raw = np.sqrt(boxrat(v, s)[0])
    out = {
        "Qsym": raw,
        "normalized_to_band": raw * RAW["S"]["band"][0] / RAW["Vi"]["band"][0],
        "relative_13": np.sqrt(boxrat(v + s0, s + v0)[0]),
    }
    if n != 13:
        out["relative_13_two"] = np.sqrt(boxrat(v + s0, s + v0, 2)).tolist()
    return out


def proxy(T):
    result = {}
    for tag in RAW:
        curve = np.array(RAW[tag]["traces"][str(T)])
        values = curve[:, 0]
        ref = RAW[tag]["band"][0]
        i = int(np.argmax(values))
        a, b = T // 2, (T + 1) // 2
        center = np.sqrt(values[a] * values[b])
        result[tag] = {
            "max_t": i,
            "max_value": values[i],
            "max_fraction": values[i] / ref,
            "center": center,
            "center_fraction": center / ref,
            "reference": ref,
        }
    return result


def main():
    q = diagnostics(S)
    ref = q["ETMC_over_FNAL_TS"][1] / (q["ETMC"][1][0] / q["FNAL"][1][0])
    out = {
        "a_fm": A,
        "p_GeV": P,
        "s_GeV2": S,
        "physical_ratio_S_over_f0": ref,
        "physical_ratio_S": q["ETMC_over_FNAL_TS"][1],
        "physical_ratio_f0": q["ETMC"][1][0] / q["FNAL"][1][0],
        "proxies": {str(n): proxy(n) for n in TS},
        "comparisons": [],
    }
    out["midpoints"] = {str(n): midpoint(n) for n in TS}
    print(out["midpoints"])
    for n in TS:
        for dest in TS:
            k = dest - n
            if k <= 0:
                continue
            for t in range(4, n - 3):
                check = side(t, n - t, k)
                out["comparisons"].append(check)
                if k % 2 == 0 and abs(2 * t - n) <= 1:
                    print(
                        n,
                        t,
                        n - t,
                        k,
                        *(round(check[z]["ratio"], 6) for z in ("D", "pi", "side")),
                        "h",
                        round(check["side"]["h_to_equal"], 3),
                        "side 2 bars",
                        check["side"]["two"],
                    )
    assert len(out["comparisons"]) == sum(n - 7 for n in TS for dest in TS if dest > n)
    (HERE / "results.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    with (HERE / "ratios.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "T_over_a",
                "t_over_a",
                "u_over_a",
                "R0",
                "bar_R0",
                "Rparallel",
                "bar_Rparallel",
                "Rperp",
                "bar_Rperp",
                "Rperp_over_R0",
                "Q_normalized",
            ]
        )
        for n in TS:
            for t in range(n):
                row = [
                    v
                    for tag in ["S", "V4", "Vi"]
                    for v in RAW[tag]["traces"][str(n)][t]
                ]
                r = row[4] / row[0]
                writer.writerow(
                    [
                        n,
                        t,
                        n - t,
                        *row,
                        r,
                        r * RAW["S"]["band"][0] / RAW["Vi"]["band"][0],
                    ]
                )
    print("Physical S/f0 ratio", ref)
    subset = [c for c in out["comparisons"] if c["k"] == 4]
    for z in ("D", "pi", "side"):
        print(
            z,
            "2bar envelope",
            min(c[z]["two"][0] for c in subset),
            max(c[z]["two"][1] for c in subset),
        )
        print(
            z,
            len(subset),
            min(c[z]["ratio"] for c in subset),
            max(c[z]["ratio"] for c in subset),
            min(c[z]["h_to_equal"] for c in subset),
        )


if __name__ == "__main__":
    main()
