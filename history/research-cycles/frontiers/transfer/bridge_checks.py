"""Physical tests, all candidates incl. explicitly rejected expressions."""

from bridge_model import Exchange, library, OUT, c, KEYS, contrasts
from base_model import R, np
import pandas as pd
from dataclasses import replace


def checks(ms, out):
    feed = []
    demands = []
    for k, m in ms.items():
        for i in c.IDS:
            q = c.DATA[i]
            if len(q.s) < 3:
                continue
            x = np.array(q.x)
            # Fresh roots and tangent curvature at the actual predicted T.
            t, phase = c.tr.upper(m, q.s, q.a, x)
            u = c.tangent(x)
            z = m.state(q.s, q.a, x, t)
            raw = 1 + np.linalg.eigvalsh(u.T @ z.h @ u) / (R * t)

            def D(T):
                return max(
                    v[0] for v in c.ps.states(q.s, q.a, m(q.s, q.a, x, T), T).values()
                )

            v = D(t)
            assert abs(v) < 1e-4
            slope = (D(t + 0.01) - D(t - 0.01)) / 0.02
            feed.append(
                dict(
                    model=k,
                    id=i,
                    liquidus=t,
                    phase=phase,
                    min_curvature=raw[0],
                    max_curvature=raw[-1],
                    slope=slope,
                )
            )
            if i in [15, 751, 524]:
                T = q.t + (-10 if i == 751 else 10)
                demands.append(
                    dict(
                        model=k,
                        id=i,
                        T=T,
                        maxD=D(T),
                        passes=(D(T) > 0 if i == 751 else D(T) < 0),
                    )
                )
    f = pd.DataFrame(feed)
    f.to_csv(out / "at_root.csv", index=False)
    print(f.min_curvature.min(), f.slope.max())
    d = pd.DataFrame(demands)
    d.to_csv(out / "demands.csv", index=False)
    print(d.groupby("id").passes.sum())
    print(
        f[f.id.isin([15, 751])]
        .pivot(index="model", columns="id", values="liquidus")
        .diff(axis=1)[751]
        .nlargest(4)
    )


def alt(ms, out):
    reduced = {**c.ps.controls()}
    for k, m in ms.items():
        if isinstance(m, Exchange):
            reduced[k] = replace(m, feedback=False)
        if k.startswith(("positive_", "negative_")):
            a, b = k.split("_")
            sign = 1 if a == "positive" else -1
            reduced[k] = c.tr.Tree(
                tuple(
                    b if sign * contrasts(s, an, False)[0][1] > 0 else "none"
                    for s, an in KEYS
                )
            )
    tmp = out / "sensitivity"
    tmp.mkdir(exist_ok=True)
    c.evaluate(reduced, tmp)


if __name__ == "__main__":
    ms, cost = library()
    out = OUT / "bridge"
    checks(ms, out)
    alt(ms, out)
    c.extra(
        {
            k: ms[k]
            for k in [
                "study38",
                "SP",
                "v12",
                "negative_q21",
                "eq_offset_entropy",
                "negative_shell",
                "mean_raw_energy",
            ]
        },
        out,
    )
