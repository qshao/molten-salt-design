from common import (
    CORE,
    Canonical,
    DATA,
    HERE,
    IDS,
    Model,
    ORDER,
    R,
    combinations,
    cv,
    decompose,
    errors,
    evaluate,
    extra,
    local_pairs,
    lru_cache,
    np,
    ps,
    save,
    select,
    sys,
    term,
    test,
)
from rubidium36 import polar
from dataclasses import dataclass

OUT = HERE / "results"
PAIRS = [("LC", "Cl"), ("LR", "F"), ("NC", "F"), ("NK", "F")]


@lru_cache(None)
def anchor(s, a, origin):
    m = ps.controls()["study38" if origin == "M" else "SP"]
    T = polar(s, a)[-2].mean()
    v = np.array([1.0, -1.0])

    def factors(t):
        return np.array(
            [
                1
                + u
                * (1 - u)
                * (v @ m.state(s, a, np.array([u, 1 - u]), t).h @ v)
                / (R * t)
                for u in [1 / 3, 2 / 3]
            ]
        )

    g = factors(T)
    # dGamma / d(T0/T) at the anchor.
    slope = (factors(T / (1 + 1e-5)) - factors(T / (1 - 1e-5))) / 2e-5
    assert min(g) > 0
    return T, g, slope


@lru_cache(None)
def quad(n):
    z, w = np.polynomial.legendre.leggauss(n)
    return (z + 1) / 2, w / 2


def binary(s, a, u, t, kind, n=16):
    T, g, d = anchor(s, a, kind[0])
    y = T / t
    if kind[1] == "E":
        f = np.log(g) + (y - 1) * d / g
        fp = d / g
        fpp = 0 * fp
    else:
        h = g + (y - 1) * d
        if min(h) <= 0:
            raise ValueError("negative anchor continuation")
        f = np.log(h)
        fp = d / h
        fpp = -fp * fp
    z, w = quad(n)
    v = 1 - u
    pts = np.r_[u * z, 1 - v * z, u]
    q = pts * (1 - pts)
    mat = np.stack([2 - 3 * pts, 3 * pts - 1], axis=1) * 4.5
    A, B, C = mat @ f, mat @ fp, mat @ fpp
    ex = np.exp(q * A)
    F = R * t * np.expm1(q * A) / q
    H = R * T * ex * B
    Cp = -R * y * y * ex * (q * B * B + C)
    # Normalized integrals of t F(t) and (1-t) F(t).
    L, J = (np.stack([F, H, Cp])[:, :-1].reshape(3, 2, n) @ (w * z)).T
    b = -u * L - v * J
    return (b[0], L[0] - J[0], (F[-1] - 2 * (v * L[0] + u * J[0])) / u / v), b[1], b[2]


@dataclass(frozen=True)
class Curve(Canonical):
    key: object
    kind: str
    parent: object = Model()

    def affected(self, s, a):
        if self.key is None:
            return True
        p, h = self.key
        return h == a and all(k in s for k in p)

    def calc(self, s, a, x, t):
        pieces = decompose(s, a, x, t)
        z = select(x, pieces, self.parent.swap, self.parent.keep)
        for i, j, key in local_pairs(s, a):
            if self.key is not None and self.key != key:
                continue
            u = (1 + x[i] - x[j]) / 2
            new = (
                pieces[1][key]
                if self.kind == "SP"
                else term(x, i, j, *binary(*key, u, t, self.kind))
            )
            z = z + (new - pieces[0][key])
        return z


def seven():
    ms = {
        **ps.controls(),
        "core": Core(),
        "all_ME": Curve(None, "ME", CORE),
    }
    # Core keeps all binary limits but changes higher mixtures.
    for key in PAIRS:
        for k in ["ME", "ML", "SE", "SL", "SP"]:
            ms["_".join((*key, k))] = Curve(key, k)
    return ms


class Core(Canonical):
    def calc(self, s, a, x, t):
        return CORE.state(s, a, x, t)

    def affected(self, s, a):
        return len(s) > 2


def anchors():
    rows = []
    for a in ("F", "Cl"):
        for s in map("".join, combinations(ORDER, 2)):
            for o in ["M", "S"]:
                T, g, d = anchor(s, a, o)
                for b in "EL":
                    if b == "L" and (s, a) not in PAIRS:
                        continue
                    err = []
                    for t in (450.0, T, 1500.0):
                        for u in [0.01, 1 / 3, 0.5, 2 / 3, 0.99]:
                            try:
                                r, j, c = binary(s, a, u, t, o + b)
                                rr, jj, cc = binary(s, a, u, t, o + b, 48)
                                err.append(
                                    max(
                                        abs(
                                            np.array([*r, j, c])
                                            - np.array([*rr, jj, cc])
                                        )
                                    )
                                )
                                if t == T and u in [1 / 3, 2 / 3]:
                                    G = 1 + u * (1 - u) * (
                                        -2 * r[0]
                                        + 2 * (1 - 2 * u) * r[1]
                                        + u * (1 - u) * r[2]
                                    ) / (R * t)
                                    assert abs(G - g[int(u > 0.5)]) < 1e-9
                            except ValueError:
                                err.append(float("inf"))
                    rows.append(
                        dict(
                            system=s + "-" + a,
                            law=o + b,
                            T=T,
                            g1=g[0],
                            g2=g[1],
                            s1=d[0],
                            s2=d[1],
                            quad_max=max(err),
                        )
                    )
    save(OUT / "anchors.csv", rows)


if __name__ == "__main__":
    ms = seven()
    if "tests" in sys.argv:
        test(ms, OUT)
    elif "curves" in sys.argv:
        extra(
            {
                k: ms[k]
                for k in [
                    "study38",
                    "SP",
                    "all_ME",
                    "LR_F_SE",
                    "NC_F_SE",
                    "NK_F_SE",
                    "NK_F_ME",
                    "NK_F_SL",
                    "LC_Cl_SL",
                ]
            },
            OUT,
        )
    else:
        anchors()
        evaluate(ms, OUT)
        cv(errors(OUT), OUT)
