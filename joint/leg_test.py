"""Interval tests of which Euclidean leg describes FNAL/MILC Fig. 39."""

import json
from pathlib import Path

from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
RAW = json.loads((HERE.parent / "multit/ratios.json").read_text())
ALL = (12, 13, 14, 16, 17)


def read(p, tag):
    if p is None:
        return RAW[tag]["band"]
    t, u = p
    return RAW[tag]["traces"][str(t + u)][t]


def box(p, h, extra=0.0):
    """Positive ratio image of two independent intervals, not a probability."""
    x, a = read(p, "Vi")
    y, b = read(p, "S")
    assert min(x - h * a - extra, y - h * b - extra) > 0
    return (x - h * a - extra) / (y + h * b + extra), (x + h * a + extra) / (
        y - h * b - extra
    )


def fit(labels=ALL, leg_cut=4, index=1, margin=0.0):
    pairs = [(t, n - t) for n in labels for t in range(leg_cut, n + 1 - leg_cut)]

    def at(h):
        groups = {}
        for p in pairs:
            groups.setdefault(p[index], []).append((box(p, h, margin), p))
        ranges = {}
        for k, v in groups.items():
            low, p = max((z[0], p) for z, p in v)
            high, w = min((z[1], p) for z, p in v)
            ranges[k] = {
                "lower": low,
                "upper": high,
                "active": [p, w],
                "gap": low - high,
            }
        return ranges

    def error(h):
        return max(v["gap"] for v in at(h).values())

    h = 0.0 if error(0.0) <= 0 else brentq(error, 0.0, 100.0, xtol=1e-12)
    limits = at(h)
    assert abs(error(h)) < 1e-10 or h == 0
    assert error(h + 1e-5) < 0
    # Explicit values at first contact, checked against every original box.
    values = {k: (r["lower"] + r["upper"]) / 2 for k, r in limits.items()}
    for p in pairs:
        lo, hi = box(p, h, margin)
        assert lo - 1e-11 <= values[p[index]] <= hi + 1e-11
    return {
        "labels": labels,
        "cut": leg_cut,
        "index": index,
        "N": len(pairs),
        "h": h,
        "margin": margin,
        "active": max(limits.values(), key=lambda r: r["gap"])["active"],
        "values": values,
    }


# Labels (12,12,16). The corresponding successive separations 13,13,17
# are also present in Table I. Both legs have identical parity in this triplet.
TRIPLE = ((8, 4), (4, 8), (4, 12))


def tail(h, extra=0.0):
    intervals = [box(p, h, extra) for p in TRIPLE]
    a, b, c = intervals[0][0], intervals[1][1], intervals[2][0]
    limit = box(None, h, extra)[1]
    # Smallest allowed outer Q values and largest middle Q make log convexity
    # easiest to satisfy at a fixed limit above all the selected values.
    assert 0 < a < b < c < limit and 2 * b > a + c
    min_limit = b + (b - a) * (c - b) / (2 * b - a - c)
    return {
        "h": h,
        "extra": extra,
        "intervals": intervals,
        "limit_upper": limit,
        "necessary_lower": min_limit,
        "shortfall": min_limit - limit,
        "determinant": (limit - a) * (limit - c) - (limit - b) ** 2,
    }


def main():
    checks = []
    for labels, cut in [
        (ALL, 4),
        (ALL, 5),
        (ALL, 6),
        (ALL, 7),
        ((12, 16), 4),
        ((12, 13, 16), 4),
    ]:
        fits = [fit(labels, cut, i) for i in (1, 0)]
        checks.extend(fits)
        print(labels, cut, fits[0]["N"], *[round(f["h"], 6) for f in fits])
    critical = brentq(lambda h: tail(h)["shortfall"], 0.0, 3.0)
    margin = brentq(lambda eps: tail(2, eps)["shortfall"], 0.0, 0.003)
    print("Moment constraint", tail(2), critical, margin)
    result = {
        "tests": checks,
        "triple": TRIPLE,
        "moment": [tail(0), tail(1), tail(2), tail(2, 0.0005)],
        "h_critical": critical,
        "extra_needed_at_h2": margin,
        "sensitivity": [fit(ALL, 4, i, 0.0005) for i in (1, 0)],
    }
    (HERE / "legs.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
