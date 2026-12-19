"""Fixed-composition closed loops and an open-chain reference, per mole of sites."""

from pathlib import Path
import sys

HERE12 = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE12.parent / "cycle10"))
from response import ROOT, contrast
from common import (
    CORE,
    DATA,
    IDS,
    Model,
    ORDER,
    R,
    ps,
    shapes,
    auxiliary,
    save,
    read,
    Canonical,
    Derivative,
    lru_cache,
    evaluate,
    test,
    extra,
    cv,
    errors,
    tangent,
    brentq,
    combinations,
    np,
)
from rubidium36 import polar
from dataclasses import dataclass

OUT = HERE12 / "results"


@lru_cache(None)
def energy(s, a, kind):
    d, k, b, A, p, *_ = polar(s, a)
    B = 6 * p / (1 - (b[:, None] + b[None, :]) / 2)
    return d, {"net": A - B, "pol": -B, "el": A}[kind] / 6


@lru_cache(None)
def words(k, n):
    W = np.indices((k,) * n).reshape(n, -1).T
    return W, np.eye(k)[W].sum(1)


def raw(x, E, t, n, verify=False, report=None):
    """Return ring minus chain. Use a gauge with largest population fixed."""
    k = len(x)
    rt = R * t
    logx = np.log(x)
    W, N = words(k, n)
    u = E[W, np.roll(W, -1, axis=1)].sum(1)
    ids = np.delete(np.arange(k), x.argmax())
    eta = logx.copy()
    for _ in range(80):
        L = N @ eta - u / rt
        shift = L.max()
        p = np.exp(L - shift)
        total = p.sum()
        p /= total
        y = p @ N / n
        r = N[:, ids] - n * y[ids]
        C = (r.T * p) @ r / n
        if np.max(abs(y / x - 1)) < 1e-12:
            break
        step = np.linalg.solve(C, (x - y)[ids])
        eta[ids] += step / max(1.0, np.max(abs(step)))
    else:
        raise ArithmeticError(("ring", x, E, t, n))
    logZ = shift + np.log(total)
    inv = np.linalg.inv(C)
    Hr = p @ u / n
    cross = (p * u) @ r / n
    cr = (p @ ((u - n * Hr) ** 2) / n - cross @ inv @ cross) / (R * t * t)
    K = np.exp(-E / rt)
    b = x.copy()
    for _ in range(80):
        P = b[:, None] * b * K
        row = P.sum(1)
        if np.max(abs(row / x - 1)) < 1e-12:
            break
        step = np.linalg.solve(P + np.diag(row), x - row)
        b *= np.exp(step / max(1.0, np.max(abs(step))))
    else:
        raise ArithmeticError(("chain", x, E, t))
    v = eta - 2 * np.log(b) + logx
    A = np.linalg.inv(P + np.diag(x))
    h = np.diag(1 / x) - 2 * A
    h[np.ix_(ids, ids)] += inv
    e = (P * E).sum(1)
    cc = ((P * E**2).sum() - 2 * e @ A @ e) / (R * t * t)
    if report is not None:
        sr = np.sqrt(x)
        for name, mat in [
            ("chain", P / sr[:, None] / sr),
            ("ring", K * np.exp((eta[:, None] + eta) * 0.5)),
        ]:
            eig = np.linalg.eigvalsh(mat)
            sub = eig[:-1] / eig[-1]
            report[name] = -rt / n * np.log1p(sum(sub**n))
            report[name + "_rho"] = max(abs(sub))
    if verify:
        sr = np.sqrt(x)
        T = K * np.exp((eta[:, None] + eta) * 0.5)
        assert abs(np.trace(np.linalg.matrix_power(T, n)) / np.exp(logZ) - 1) < 1e-11
        edge = np.zeros_like(K)
        np.add.at(edge, (W[:, 0], W[:, 1]), p)
        assert (
            np.max(abs(edge.sum(0) - x)) < 1e-11 and np.max(abs(edge - edge.T)) < 1e-11
        )
        assert abs((edge * E).sum() - Hr) < 1e-7
        assert abs(np.linalg.eigvalsh(P / sr[:, None] / sr)[-1] - 1) < 1e-11
        assert min(cr, cc) > -1e-8
    return Derivative(rt * (x @ v - logZ / n), rt * v, rt * h, Hr - e.sum(), cr - cc)


@lru_cache(50000)
def binary(z, u, t, n):
    return raw(np.array([u, 1 - u]), np.array([[0.0, z], [z, 0.0]]), t, n)


def project(x, d, E, t, n, ext):
    z = raw(x, E, t, n)
    I = np.eye(len(x))
    for i, j in combinations(range(len(x)), 2):
        if ext == "half":
            a = (1 + I[i] - I[j]) / 2
        else:
            l = (d - d[j]) ** 2
            r = (d - d[i]) ** 2
            a = np.divide(l, l + r, out=np.full_like(l, 0.5), where=l + r > 0)
            a[i] = 1
            a[j] = 0
        u = a @ x
        q = u * (1 - u)
        D = binary(E[i, j], u, t, n)
        b = D.g / q
        bp = (D.v[0] - D.v[1] - (1 - 2 * u) * b) / q
        bpp = (
            D.h[0, 0] + D.h[1, 1] - D.h[0, 1] - D.h[1, 0] + 2 * b - 2 * (1 - 2 * u) * bp
        ) / q
        y = x[i] * x[j]
        g = x[j] * I[i] + x[i] * I[j]
        h = (
            b * (np.outer(I[i], I[j]) + np.outer(I[j], I[i]))
            + bp * (np.outer(g, a) + np.outer(a, g))
            + y * bpp * np.outer(a, a)
        )
        z = z - Derivative(
            y * b, b * g + y * bp * a, h, y / q * D.enthalpy, y / q * D.cp
        )
    return z


@lru_cache(20000)
def correction(s, a, X, t, n, kind, ext):
    x = np.array(X)
    return project(x / x.sum(), *energy(s, a, kind), t, n, ext)


@dataclass(frozen=True)
class Ring(Canonical):
    n: int
    kind: str
    ext: str
    parent: object = CORE

    def affected(self, s, a):
        return len(s) > 2

    def calc(self, s, a, x, t):
        z = self.parent.state(s, a, x, t)
        if len(s) < 3:
            return z
        return z + correction(s, a, tuple(x), t, self.n, self.kind, self.ext)


def models():
    ms = {**ps.controls(), "core": CORE}
    for n in [3, 4]:
        for kind in ["net", "pol", "el"]:
            for ext in ["dist", "half"]:
                for base, parent in [("core", CORE), ("diag", Model())]:
                    ms[f"{base}_{n}_{kind}_{ext}"] = Ring(n, kind, ext, parent)
    return ms


def screen(ms):
    rows = []
    t = 904.15
    wts = [
        r
        for r in read(ROOT / "cycle6/results/refined_witness.csv")
        if (r["base"], r["solid"], r["T"], r["degree"])
        == ("study38", "2500", "904.15", "5")
    ]
    assert (
        abs(sum(float(r["weight"]) for r in wts if r["trial"] != "curvature") - 1)
        < 1e-8
    )
    for name, m in ms.items():
        v = min(
            contrast(
                name,
                m,
                15,
                751,
                np.array(DATA[15].x),
                np.array(DATA[751].x),
                861.2,
                DATA[751].t - 10,
            ),
            key=lambda r: r["gap"],
        )
        x = np.array(DATA[524].x)
        s = "NKR"
        st = ps.states(s, "F", m(s, "F", x, t), t)

        q = 0
        for r in wts:
            w, d = [np.array([float(r[p + i]) for i in s]) for p in ["x", "v"]]
            if r["trial"] == "curvature":
                off = -d @ m.state(s, "F", w, t).h @ d - R * t * sum(d * d / w)
            else:
                off = (
                    sum(st[k][0] * p for k, p in zip(s, w))
                    - R * t * w[w > 0] @ np.log(w[w > 0])
                    - 2500 * w[1] * w[2]
                )
            q += float(r["weight"]) * off
        rows.append(dict(**v, hot_drive=max(p[0] for p in st.values()), witness=q))
    save(OUT / "pretest.csv", rows)


if __name__ == "__main__":
    ms = models()
    if len(sys.argv) == 1:
        screen(ms)
        assert not evaluate(ms, OUT)
    elif sys.argv[1] == "tests":
        test({k: v for k, v in ms.items() if isinstance(v, Ring)}, OUT)
    elif sys.argv[1] == "extra":
        extra(ms, OUT, False)
    elif sys.argv[1] == "curves":
        shapes.OUT = OUT
        shapes.run({k: v for k, v in ms.items() if not k.endswith("_half")}, "")
