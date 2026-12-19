"""Independent enclosure of fixed-feed thermal signs and reference curvature."""

import pandas as pd
import csv
from tempfile import TemporaryDirectory
from interval import (
    I,
    f,
    down,
    up,
    IR,
    dot,
    mv,
    coefficients,
    feed,
    thermal,
    standards,
    inv,
    temp,
    mix,
    plus,
    minus,
    drives,
    limit,
)
from base import OUT, N, L, DATA, anchor
from enclose import compile_in, test


def check_curvature():
    rows = []
    with TemporaryDirectory() as tmp:
        exe = compile_in(tmp)
        for s, t, bounds in [
            (L, 850, (0.4, 2.3)),
            (L, 950, (0.4, 2.13)),
            (N, 937.671568627451, (0.7, 1.15)),
        ]:
            for upper, w in enumerate(bounds):
                # Enclose the exact decimal reference, including binary conversion.
                r = test(exe, s, t - 1e-8, t + 1e-8, w, upper, lam=0)
                assert r["success"] == 1
                rows.append(r)
    pd.DataFrame(rows).to_csv(OUT / "reference.csv", index=False)


def heat(s, x, lo, hi):
    # Pair enthalpies are increasing by the positive two-state heat capacities.
    G, H = thermal(s, lo)
    Hmax = thermal(s, hi)[1]
    d, k, eta, _, _, _, A = coefficients(s)
    rad = dot(d, [a * b for a, b in zip(x, k)]) / dot(x, k)
    radial = [eta * k[i] * (d[i] - rad) ** 2 / 2 for i in range(3)]
    row = mv(H, x)
    pair = dot(x, mv(Hmax, x)) / 2
    x2 = [v**2 for v in x]
    B = mv(A, x)
    D = mv(list(zip(*A)), x2)
    block = dot(x2, B)
    h = [
        radial[i] + row[i] - pair + 2 * x[i] * B[i] + D[i] - 2 * block for i in range(3)
    ]
    r = []
    for z, (_, a, b, c, e, k0) in zip(h, standards(s)):
        assert -2 * c * hi - e > 0 and k0 <= 0
        r.append(z + a - c * lo * lo - e * lo + 2 * k0 / lo)
    out = dict(zip(s, r))
    out["KC"] = min(r[2], I(".75") * r[2] + I(".25") * (r[1] - 10448))
    if s == N:
        out["NK"] = min(r[1], I(".95") * r[1] + I(".05") * (r[0] - 24770))
    else:
        out["LC"] = I(22300) + (h[0] + h[2]) / 2
    return out


def run():
    check_curvature()
    rows = []
    table = list(csv.DictReader((OUT / "total.csv").open()))
    for row in table:
        name = row["group"]
        i = int(row["i"])
        s = DATA[i].s
        x = feed(i)
        q = [I(row["q" + str(k)]) for k in range(3)]
        if i == anchor[s]:
            q = minus(inv(s, temp(i)), mix(s, x, temp(i)))
        if i == 751 and name == "limiting":
            q = limit(I(".12"))[1]
        low, high = (840, 1050) if s == N else (650, 950)
        active = []
        inactive = []
        for t in range(low, high, 10):
            lo = I(t)
            hi = I(t + 10)
            h = heat(s, x, lo, hi)
            if min(h.values()) <= 0:
                D = drives(s, plus(mix(s, x, lo), q), lo)
            for key, v in h.items():
                if v > 0:
                    active.append(down(v))
                else:
                    inactive.append(up(D[key] - v * (1 / lo - 1 / hi) / IR))
        assert min(active) > 0 and max(inactive, default=-1) < 0
        rows.append(
            dict(
                group=name,
                i=i,
                min_positive_Jmol=min(active),
                inactive_count=len(inactive),
                max_inactive_drive_RT=max(inactive, default=None),
            )
        )
        if i == anchor[s]:
            D = drives(s, inv(s, temp(i)), temp(i))
            winners = {"N", "NK", "KC"} if s == N else {"L", "K", "LC"}
            assert all(v < 0 for k, v in D.items() if k not in winners)
            assert all(
                v.a <= 0 <= v.b and up(v) - down(v) < 1e-40
                for k, v in D.items()
                if k in winners
            )
            if s == L:
                assert x[0] > x[2] > 0 and x[1] > 0
            print(name, "invariant", flush=True)
    df = pd.DataFrame(rows)
    print(
        df.groupby("group").agg(
            {"min_positive_Jmol": "min", "max_inactive_drive_RT": "max"}
        )
    )
    df.to_csv(OUT / "thermal_signs.csv", index=False)


if __name__ == "__main__":
    run()
