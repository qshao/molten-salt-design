"""Binary-face preservation, analytic derivatives and section diagnostics."""

from higher import c, np, pd, FOLDER, Invariant, library, contact, resolved, R, EUT
from project import state
from count_law import from_raw
from itertools import combinations
from multiprocessing import Pool


def run():
    ms, cost = library()
    choice = [
        "study38",
        "SP",
        "core",
        "core_pair_1",
        "core_bath_1",
        "core_bath_2",
        "parent_bath_3",
        "parent_pair_513",
    ]
    c.extra({k: ms[k] for k in choice}, FOLDER)


def check():
    ms, cost = library()
    rng = np.random.default_rng(823)
    dev = []
    for key, m in ms.items():
        if not isinstance(m, Invariant):
            continue
        for J in m.inputs:
            r = contact(J)
            for t in [r.T, 1150.0]:
                x = float(rng.uniform(0.05, 0.95))
                target = state(r, "mol", "rad", "S", x, t)
                v = from_raw(m.state(r.s, r.a, np.array([x, 1 - x]), t))
                assert np.allclose(
                    list(vars(v).values()), list(vars(target).values()), atol=1.0e-6
                )
        for tri, a in sorted(
            {(c.DATA[i].s, c.DATA[i].a) for i in c.IDS if len(c.DATA[i].s) > 2}
        ):
            if not resolved(tri, a, m.inputs):
                continue
            t = float(rng.uniform(720.0, 1250.0))
            x = rng.dirichlet(np.full(len(tri), 2.0))
            u = rng.normal(size=len(x))
            u -= u.mean()
            u /= np.linalg.norm(u)
            z = m.state(tri, a, x, t)
            rev = m.state(tri[::-1], a, x[::-1], t)
            assert np.allclose(z.mu(x), rev.mu(x[::-1])[::-1], atol=1e-6)
            delta = 2.0e-6
            l, r = [m.state(tri, a, x + s * delta * u, t) for s in (-1, 1)]
            d = (r.g - l.g) / (2 * delta) - z.v @ u
            k = (r.v - l.v) @ u / (2 * delta) - u @ z.h @ u
            assert abs(d) < 0.001 and abs(k) < 0.01, (key, d, k)
            l, r = [m.state(tri, a, x, t + s * 0.01) for s in (-1, 1)]
            H = z.g - t * (r.g - l.g) / 0.02 - z.enthalpy
            cp = (r.enthalpy - l.enthalpy) / 0.02 - z.cp
            assert abs(H) < 0.001 and abs(cp) < 1e-5
            max_err = 0.0
            for i, j in combinations(range(len(x)), 2):
                w = np.array([0.37, 0.63])
                v = np.full(len(x), 1.0e-10)
                v[[i, j]] = w * (1 - (len(x) - 2) * 1.0e-10)
                old = m.state(tri, a, v, t)
                new = m.state(tri[i] + tri[j], a, w, t)
                max_err = max(max_err, max(abs(old.mu(v)[[i, j]] - new.mu(w))))
            assert max_err < 0.005, (key, max_err)
            dev.append(
                dict(
                    model=key,
                    system=tri + "-" + a,
                    edge=max_err,
                    grad=d,
                    hess=k,
                    H=H,
                    cp=cp,
                )
            )
    f = pd.DataFrame(dev)
    f.to_csv(FOLDER / "checks.csv", index=False)
    print(len(f), f.iloc[:, 2:].abs().max())


if __name__ == "__main__":
    check()
    run()
