"""Terminal labels deduced only when a cooler point rules out the other pure solid."""

from solute import (
    SIMPLE,
    c,
    OUT,
    R,
    np,
    pd,
    product,
    records,
    panels,
    limit,
    Test,
    cover,
)
from sensitivity import fusion
from functools import lru_cache


def survey():
    rows = []
    for j in SIMPLE:
        ref = c.DATA[j]
        for u, v in product(records(j, "all"), repeat=2):
            B, A = u.t - 10, v.t + 10
            if B <= A or abs(u.x - v.x) < 1.0e-10:
                continue
            s = int(u.x > v.x)
            z, w = (1 - u.x, 1 - v.x) if s else (u.x, v.x)
            k = ref.s[1 - s]
            D = c.ps.drives(ref.s, ref.a, np.zeros(2), B)[k] / (R * B)
            if D <= 0:
                continue
            hf = fusion(k, ref.a, B)
            a = dict(
                j=j,
                system=ref.s + "-" + ref.a,
                host=k,
                hot=u.id,
                cold=v.id,
                source1=u.source,
                source2=v.source,
                same=u.source == v.source,
                A=A,
                B=B,
                z=z,
                w=w,
                d=D,
                hf=hf,
            )
            for scale in [0.5, 0.75, 1.0]:
                delta = hf * scale / R * (1 / A - 1 / B)
                t = Test(z, w, D, delta)
                m = 0
                for n in range(1, 9):
                    if not limit(n, **t.__dict__)["excluded"]:
                        break
                    m = n
                rows.append(dict(**a, scale=scale, delta=delta, excluded_through=m))
    q = pd.DataFrame(rows)
    q.to_csv(OUT / "solute_survey.csv", index=False)
    print(
        q[q.same]
        .groupby(["system", "scale"])
        .excluded_through.max()
        .unstack()
        .to_string()
    )
    print(q.groupby(["system", "scale"]).excluded_through.max().unstack().to_string())
    print(
        q[q.same]
        .nlargest(7, "excluded_through")[
            ["system", "hot", "cold", "source1", "scale", "excluded_through"]
        ]
        .to_string(index=False)
    )
    return q


def positive():
    rng = np.random.default_rng(594)
    rows = []
    for j in range(180):
        n = j % 9 + 1
        s, k = zip(*[(m, k) for m in range(1, n + 1) for k in range(m + 1)])
        s = np.array(s)
        k = np.array(k)
        a = rng.lognormal(0, 1, len(s))
        for u in [k == 0, s == k]:
            a[u] /= sum(a[u])
        from scipy.optimize import brentq

        def at(D):
            f = lambda h: a @ np.exp(k * h - D * s) - 1
            h = brentq(f, -100.0, max(D + 5, 5.0))
            W = a * np.exp(k * h - D * s)
            return W @ k / (W @ s), h

        d = rng.uniform(0.02, 1.0)
        E = rng.uniform(0.005, 0.6)
        z, p = at(d)
        w, q = at(d + E)
        m = limit(n, z, w, d, E)
        assert not m["excluded"]
        if n >= 2:
            from solute import trial

            lo, hi = E / w, E / z
            gap, _ = trial(n, Test(z, w, d, E), q - p, q - p)
            assert gap <= 1.0e-8 and lo < q - p < hi
        else:
            gap = 0.0
        rows.append(
            dict(j=j, n=n, z=z, w=w, d=d, delta=E, analytic=m["minimum"], dual=gap)
        )
    pd.DataFrame(rows).to_csv(OUT / "solute_random.csv", index=False)


if __name__ == "__main__":
    survey()
    positive()
