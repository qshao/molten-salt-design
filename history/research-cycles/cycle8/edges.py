"""Maximum entropy on three-edge shells with prescribed shared pair margins."""

from pathlib import Path
import sys

BASE8 = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE8.parent / "cycle7"))
from common import (
    CORE,
    Canonical,
    DATA,
    Derivative,
    R,
    combinations,
    cv,
    errors,
    evaluate,
    extra,
    lru_cache,
    np,
    ps,
    read,
    save,
    tangent,
    test,
    tr,
)
from dataclasses import dataclass
from itertools import combinations_with_replacement

OUT = BASE8 / "results"


@lru_cache(None)
def layout(n, kind):
    edges = list(combinations_with_replacement(range(n), 2))
    mat = np.zeros((len(edges), n, n))
    for h, (i, j) in enumerate(edges):
        mat[h, i, j] = 2
        mat[h, j, i] = 2
    M = []
    c = []
    for i, j, k in combinations(range(n), 3):
        for typ, sites, w in [
            ("join", [(i, j), (k, k), (k, k)], 3),
            ("apart", [(i, k), (j, k), (k, k)], 6),
        ]:
            if kind not in [typ, "both", "free"]:
                continue
            M.append(np.bincount([edges.index(z) for z in sites], minlength=len(edges)))
            c.append(
                w * (1 if kind in ["both", "free"] else (5 if typ == "join" else 1.25))
            )
    return mat, np.array(M), np.array(c)


@lru_cache(50000)
def shell(X, kind, mult):
    x = np.array(X)
    n = len(x)
    mat, M, c = layout(n, kind)
    J = mat @ x
    r = J @ x / 2
    assert abs(r.sum() - 1) < 1e-8
    c = c * mult

    def moments(l):
        q = r * np.exp(l)
        S = q.sum()
        p = c * np.exp(M @ np.log(q))
        Z = S**3 + p.sum()
        d = 3 * q * S * S + p @ M
        H = 6 * S * np.outer(q, q) + 3 * S * S * np.diag(q) + M.T @ (p[:, None] * M)
        return Z, d, H, p

    l = np.zeros(len(r))
    if kind == "free":
        Z, d, H, p = moments(l)
        g = -np.log(Z)
        grad = -d / (Z * r)
        h = (np.outer(d, d) / Z - H + np.diag(d)) / (Z * np.outer(r, r))
        residual = max(abs(d / (3 * Z) - r))
    else:
        # The additive gauge is fixed by the unnormalized mean, giving Z=1.
        for it in range(60):
            Z, d, H, p = moments(l)
            err = d - 3 * r
            residual = max(abs(err) / r)
            if residual < 2e-11:
                break
            step = np.linalg.solve(H, err)
            l -= step / max(1, max(abs(step)) / 2)
        else:
            raise RuntimeError(("edge solve", kind, X, residual))
        assert abs(Z - 1) < 1e-10 and max(p) <= 1, (Z, p, d, r, X, residual)
        g = 3 * r @ l
        grad = 3 * l
        h = 9 * np.linalg.inv(H) - np.diag(3 / r)
    hessian = J.T @ h @ J + np.einsum("k,kij->ij", grad, mat)
    return Derivative(g, J.T @ grad, hessian, 0.0, 0.0), residual, p.sum() / Z


@dataclass(frozen=True)
class Edge(Canonical):
    kind: str
    mult: int
    density: float = 1.0
    base: object = CORE

    def affected(self, s, a):
        return len(s) > 2

    def calc(self, s, a, x, t):
        z = self.base.state(s, a, x, t)
        if len(s) == 2 or self.mult == 0:
            return z
        return z + shell(tuple(x), self.kind, self.mult)[0] * (R * t * self.density)


def eight():
    ms = {**ps.controls(), "core": Edge("free", 0), "V12": Edge("free", 0, 1, tr.BASE)}
    for parent, prefix in [(CORE, "C"), (tr.BASE, "V")]:
        for kind in ["free", "join", "apart", "both"]:
            for m in [1, 4]:
                ms[f"{prefix}_{kind}{m}"] = Edge(kind, m, 1, parent)
            if kind != "free":
                ms[f"{prefix}_{kind}Half"] = Edge(kind, 4, 0.5, parent)
    return ms


def rbtest(ms):
    rows = []
    corners = []
    bound = []
    for name, m in ms.items():
        q = DATA[524]
        x = np.array(q.x)
        s, a = q.s, q.a
        for t in [904.15, 914.15]:
            mu = m(s, a, x, t)
            e = ps.states(s, a, mu, t)
            r = 0.0
            for z in read(BASE8.parent / "cycle6/results/refined_witness.csv"):
                if (
                    z["base"] != "study38"
                    or z["degree"] != "5"
                    or z["solid"] != "2500"
                    or float(z["T"]) != t
                ):
                    continue
                y, v = [np.array([float(z[l + k]) for k in s]) for l in ("x", "v")]
                if z["trial"] == "curvature":
                    off = -v @ m.state(s, a, y, t).h @ v - R * t * sum(v * v / y)
                else:
                    off = sum(e[k][0] * f for k, f in zip(s, y))
                    if y[1] > 0:
                        off -= R * t * y[1:] @ np.log(y[1:]) + 2500 * y[1] * y[2]
                r += float(z["weight"]) * off
            vals = []
            for z in [
                0.0001,
                0.0005,
                0.001,
                0.002,
                0.005,
                0.01,
                0.015,
                0.02,
                0.025,
                0.03,
                0.04,
                0.05,
                0.08,
                0.12,
                0.18,
                0.25,
                0.33,
            ]:
                y = np.array([z, z, 1 - 2 * z])
                U = tangent(y)
                vals.append(
                    1 + np.linalg.eigvalsh(U.T @ m.state(s, a, y, t).h @ U)[0] / (R * t)
                )
                corners.append(dict(model=name, T=t, z=z, relative_min=vals[-1]))
            rows.append(
                dict(
                    model=name,
                    T=t,
                    witness=r,
                    max_drive=max(f for f, y in e.values()),
                    pure_R=e["R"][0],
                    corner_min=min(vals),
                )
            )
    save(OUT / "witness.csv", rows)
    save(OUT / "corners.csv", corners)
    for n in [3, 4, 5]:
        for x in [
            tuple(np.ones(n) / n),
            tuple(np.arange(1, n + 1) / sum(range(1, n + 1))),
        ] + ([(0.21, 0.05, 0.74)] if n == 3 else []):
            for k in ["join", "apart", "both"]:
                for c in [1, 4]:
                    h, res, active = shell(x, k, c)
                    free = shell(x, "free", c)[0].g
                    assert free - 1e-9 <= h.g <= 1e-10
                    bound.append(
                        dict(
                            n=n,
                            x=str(x),
                            kind=k,
                            mult=c,
                            residual=res,
                            active=active,
                            constrained=h.g,
                            free=free,
                        )
                    )
    save(OUT / "margins.csv", bound)


if __name__ == "__main__":
    ms = eight()
    if "tests" in sys.argv:
        test(ms, OUT)
    elif "curves" in sys.argv:
        extra(
            {
                k: ms[k]
                for k in [
                    "study38",
                    "SP",
                    "C_join1",
                    "C_apart1",
                    "C_both4",
                    "V_join4",
                    "V_apart4",
                    "V_both4",
                ]
            },
            OUT,
        )
    else:
        rbtest(ms)
        evaluate(ms, OUT)
        cv(errors(OUT), OUT)
