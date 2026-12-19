"""Direct latent-heat controls, supporting planes, convexity and limiting cases."""

from window import (
    D,
    point,
    partial,
    values,
    cp_upper,
    feed,
    temp,
    up,
    down,
    MODELS,
    np,
    pd,
    OUT,
    c,
    actual,
)
from support import trial, ledger, groups, solve, support, phi
from interval import I
from itertools import product


def test_controls():
    v = []
    for k, j in product(MODELS, [54, 55, 56, 57, 97, 100, 108, 109, 116, 750, 751]):
        q = D[j]
        [i for i in D.values() if i.s == q.s and i.a == q.a]
        for dt in [-10, 0, 10]:
            t = q.t + dt

            def d(t):
                return {
                    lab: v / t
                    for lab, v in c.ps.drives(q.s, q.a, values(k, q, t), t).items()
                }

            dp = d(t - 0.01)
            dm = d(t + 0.01)
            heats = {lab: (dp[lab] - dm[lab]) * t * t / 0.02 for lab in dm}
            out = c.ps.states(q.s, q.a, values(k, q, t), t)
            cpm = (partial(k, q, t + 0.1) - partial(k, q, t - 0.1)) / 0.2
            if k == "study38":
                cp = cp_upper(q.s, feed(j), I(t - 0.10001), I(t + 0.10001))
                assert all(
                    down(a) - 0.0002 < b < up(a) + 0.0002 for a, b in zip(cp, cpm)
                )
            else:
                assert max(abs(cpm)) < 0.001
            for l, (p, x) in out.items():
                v.append(
                    dict(
                        model=k,
                        i=j,
                        t=t,
                        key=l,
                        w="/".join(str(a) for a in x),
                        heat=heats[l],
                        drive=p,
                        active=max(dp, key=dp.get) == l,
                    )
                )
    f = pd.DataFrame(v)
    f.to_csv(OUT / "existing_heats.csv", index=False)
    print(
        f[f.i.isin([750, 751, 57, 109])]
        .groupby(["model", "i"])
        .heat.agg(["min", "max"])
    )


def synthetic():
    # A crystal with h_s = a+bT+K*T log(T/U) in an ideal binary.
    rng = np.random.default_rng(81)
    for _ in range(500):
        u = rng.uniform(800, 1150)
        z = rng.dirichlet([2.0, 2.0])
        w = rng.dirichlet([2.0, 2.0])
        L = rng.uniform(0, 150)
        H = rng.uniform(4000, 30000)
        # S(u) = w.mu(z,u), S-uS' = -H. Choose C<u and tilt p(C) until w.p(C)=S(C).
        T = u - rng.uniform(1, 45)
        from support import R

        S = lambda t: t * R * (w @ np.log(z)) + (t / u - 1) * H + L * phi(t, u)
        e = (S(T) - T * R * (w @ np.log(w))) / (R * T)
        if e >= 0:
            continue
        from scipy.optimize import brentq

        y = brentq(
            lambda y: w[0] * np.log(y / w[0]) + w[1] * np.log((1 - y) / w[1]) - e,
            1e-40,
            w[0],
            xtol=1e-30,
        )
        p = R * T * np.log([y, 1 - y])
        A = (p - T * R * np.log(z)) @ w
        b = (L * phi(T, u) - A) / (1 - T / u)
        assert abs(b - H) < 0.001
    # Direct comparison to a known solid when every feed is from model roots.
    records = []
    for k in MODELS:
        for i in [15, 56, 109, 750, 751]:
            q = D[i]
            x = np.array(q.x)
            t, win = c.tr.upper(MODELS[k], q.s, q.a, x)

            def d(a):
                return c.ps.drives(q.s, q.a, values(k, q, a), a)[win] / a

            heat = (d(t - 0.005) - d(t + 0.005)) * t * t / 0.01
            g = [z for z in D.values() if z.s == q.s and z.a == q.a]
            from dataclasses import replace

            gg = []
            for z in g:
                T, _ = c.tr.upper(MODELS[k], z.s, z.a, np.array(z.x))
                if z.i != q.i:
                    gg.append(replace(z, t=T + 0.0001))
            res = trial(k, replace(q, t=t), gg, 100, 0)
            assert res["H"] * 1000 >= heat - 0.02
            records.append(
                dict(model=k, i=i, T=t, win=win, heat=heat, Hmax=1000 * res["H"])
            )
    pd.DataFrame(records).to_csv(OUT / "synthetic_solid.csv", index=False)


if __name__ == "__main__":
    test_controls()
    synthetic()
