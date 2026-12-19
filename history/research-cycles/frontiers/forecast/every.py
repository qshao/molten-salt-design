"""Forecast certificates with complete composition withholding and no primary labels."""

from unknown import splits, rows, consistent, make, envelope, upper, thresholds
from basinproof import P, r, weights
from local import np, pd, OUT, root, drive, R, brentq
from itertools import combinations
from multiprocessing import Pool
import json


def certificate(seq, v, L, dx=0.0, B=0, U=800):
    cases = []
    for split in splits(seq, 2.0):
        n = sum(1 - i for _, i in split)
        con = rows(r, split, "cal", 2.0, dx, B, U)
        o, z = consistent(con, tol=1.0e-10)
        if not z.solved:
            o, z = consistent(con, tol=1.0e-8)
        assert z.solved
        if z.obj > L + 0.00001:
            cases.append(dict(n=n, excluded=weights(None, o.multipliers[1:], con)))
            continue

        interval = []
        for s in (0, 1):
            for sign in (-1, 1):
                x = v.x + sign * (2 * s - 1) * dx
                o = make(r, x, "cal", L, con)
                sol = o.solve(-sign * o.value(x, s), 1.0e-10)
                if not sol.solved:
                    sol = o.solve(-sign * o.value(x, s), 1.0e-8)
                assert sol.solved
                y = upper(con, x, L, [(s, sign)], o.multipliers[1:])

                def g(t):
                    return drive(r, s, x, t, "cal") + sign * (
                        y + B * abs(1 / t - 1 / U) / R
                    )

                if B:
                    # Only a signed probe is needed. Verify this probe independently.
                    t = 599.0 if g(600.0) < 0 else brentq(g, 600.0, 1100.0)
                else:
                    t = root(r, s, x, "cal", sign * y)
                if np.isnan(t):
                    assert g(600.0) < 0 or g(1100.0) > 0
                    t = 599.0 if g(600.0) < 0 else 1101.0
                interval.append(weights((s, sign, float(t)), o.multipliers[1:], con))
        cases.append(dict(n=n, interval=interval))
    return dict(train=[w.id for w in seq], key=v.id, L=L, cases=cases)


def trial(v):
    seq = [q for q in P if v.id != q.id]
    sets = []
    for split in splits(seq, 2.0):
        con = rows(r, split, "cal", 2.0)
        val, lo, st = thresholds(con)
        assert abs(val - lo) < 0.0002
        sets.append((val, con))
    opt = min(q for q, c in sets)
    table = []
    for law, L in [(str(x), x) for x in [15.753, 16.0, 17.0, 18.0, 20.0, 24.0]] + [
        ("adapt125", max(6.0, opt * 1.25)),
        ("adapt150", max(6.0, opt * 1.5)),
    ]:
        a = [envelope(r, v.x, "cal", L, con) for val, con in sets if val < L]
        p = min(y["low"] for y in a)
        q = max(y["high"] for y in a)
        table.append(
            dict(
                target=v.id,
                law=law,
                opt=opt,
                L=L,
                options=len(a),
                x=v.x,
                t=v.t,
                low=p,
                high=q,
                mid=(p + q) / 2,
                error=(p + q) / 2 - v.t,
                width=q - p,
                overlap=p - 2 <= v.t <= q + 2,
                contained=p <= v.t <= q,
            )
        )
    certs = [certificate(seq, v, L) for L in [16, 17, 17.505, 22.21, 24]]
    return table, certs


def run():
    with Pool(4) as p:
        z = p.map(trial, P)
    d = pd.DataFrame([a for t, u in z for a in t])
    d.to_csv(OUT / "every.csv", index=False)
    (OUT / "every.json").write_text(json.dumps([a for t, u in z for a in u]))
    q = []
    for law, g in d.groupby("law"):
        q.append(
            dict(
                law=law,
                rms=np.sqrt(np.mean(g.error**2)),
                maxerr=abs(g.error).max(),
                inside=(abs(g.error) <= 2).sum(),
                outside=max(0, abs(g.error).max() - 2),
                strict=(abs(g.error) < 10).sum(),
                center=g.contained.sum(),
                overlap=g.overlap.sum(),
                widest=g.width.max(),
                guaranteed=(g.width < 16).sum(),
                under=(g.L < 15.75284).sum(),
            )
        )
    A = pd.DataFrame(q)
    print(A.round(4).to_string(index=False))
    A.to_csv(OUT / "every_scores.csv", index=False)


if __name__ == "__main__":
    run()
