"""Check the analytic molecular derivatives, including relaxation of internal populations."""

import numpy as np
from direction42 import DIRECTION
from trimer42 import TRI
from network42 import NET
from validate import check
from context42 import OUT, save, R, tangent, fmt
import multiprocessing as mp


def test(p):
    name, law = p
    rng = np.random.default_rng(962700)
    checks = []
    edges = []
    pop = []
    for s in ["LNK", "LK", "NK", "LN"]:
        n = len(s)
        for i in range(30 if n == 3 else 8):
            x = 0.05 + (1 - 0.05 * n) * rng.dirichlet(np.ones(n))
            t = rng.uniform(470, 1420)
            q = check(i, s, "Cl", x, t, name, law, rng)
            q.update(x=fmt(x))
            checks.append(q)
        if n == 2:
            js = ["LNK".index(i) for i in s]
            for u in [0.1, 0.45, 0.9]:
                for t in [520.0, 800.0, 1400.0]:
                    x = np.array([u, 1 - u])
                    y = np.full(3, 1.0e-7)
                    y[js] = x * (1.0 - 1.0e-7)
                    a = law.state(s, "Cl", x, t)
                    b = law.state("LNK", "Cl", y, t)
                    e = max(abs(a.mu(x) - b.mu(y)[js]))
                    assert e < 0.02, (name, e)
                    edges.append(
                        dict(
                            model=name,
                            pair=s,
                            u=u,
                            T=t,
                            mu=e,
                            g=abs(a.g - b.g),
                            H=abs(a.enthalpy - b.enthalpy),
                        )
                    )
    rng = np.random.default_rng(120741)
    for i in range(100):
        t = rng.uniform(450, 1500)
        x = 0.0001 + 0.9997 * rng.dirichlet([0.65] * 3)
        if name in NET:
            a, z, g, V = law.solve("LNK", x, t)
            grad = max(abs(g))
            bound = np.linalg.eigvalsh(V)[0]
        else:
            a = law.state("LNK", "Cl", x, t)
            grad = bound = ""
        B = tangent(x)
        c = 1 + np.linalg.eigvalsh(B.T @ a.h @ B)[0] / (R * t)
        pop.append(
            dict(model=name, x=fmt(x), T=t, internal=grad, curv=bound, ideal=c, cp=a.cp)
        )
    return checks, edges, pop


def main():
    with mp.Pool(4) as pool:
        runs = pool.map(test, list({**NET, **TRI, **DIRECTION}.items()))
    for i, n in enumerate(["derivatives", "limits", "populations"]):
        q = [row for p in runs for row in p[i]]
        save(OUT / ("network_" + n + ".csv"), q)
        print(n, len(q))
        for key in (
            ["grad", "gd", "projected_H", "enthalpy", "Cp"]
            if i == 0
            else ["mu", "g", "H"]
            if i == 1
            else ["ideal", "internal", "cp"]
        ):
            a = [v[key] for v in q if v[key] != ""]
            print(key, min(a), max(a))


if __name__ == "__main__":
    main()
