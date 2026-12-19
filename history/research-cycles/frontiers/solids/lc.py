"""Formation-free analysis of the 606-630-632 sequence on the chloride edge."""

import sys
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "binary"))
from edge_contact import c, R, np, pd, brentq, system, OUT as O

OUT = O.parent / "solids"
OUT.mkdir(exist_ok=True)
MODELS = c.ps.controls()


def pixel(v):
    return (v - 137.5) / 644


def px(x):
    return x * 644 + 137.5


def amounts(x):
    return np.array([x, 1 - x])


@lru_cache(100000)
def mu(k, t, x):
    return MODELS[k]("LC", "Cl", amounts(x), t)


def F(k, t, x, y):
    return mu(k, t, x) @ amounts(y)


@lru_cache(None)
def terminal(k, t, name):
    def v(x):
        return c.ps.drives("LC", "Cl", mu(k, t, x), t)[name]

    return brentq(v, 0.0001, 0.9999, xtol=1e-14)


def phi(T, U):
    """T log(T/U)-(T-U)"""
    return T * np.log1p((T - U) / U) - (T - U)


def bound(k, p=466, q=477, e=None, E=606.0, P=630.0, U=632.0, y=0.4, cap=100.0):
    # Contact at U, P. At E thermal support only.
    if e is None:
        e = terminal(k, E, "L")
    u = pixel(p)
    a = pixel(q)
    z = (U - P) / (P - E)
    den = phi(U, P) + z * phi(E, P)
    d = mu(k, U, u) - mu(k, P, a) + z * (mu(k, E, e) - mu(k, P, a))
    req = d @ amounts(y) / den
    aa = d[0] - d[1]
    root = (den * cap - d[1]) / aa if abs(aa) > 1e-11 else np.nan
    return dict(
        model=k,
        E=E,
        P=P,
        U=U,
        u=u,
        a=a,
        e=e,
        y=y,
        gap=U - P,
        pxU=p,
        pxP=q,
        melting_right=e > a,
        peritectic=a > 0.5,
        order=u < a,
        defect=d @ amounts(y),
        factor=den,
        Cp_required=req,
        cap=cap,
        excess=(req - cap) * den,
        y_boundary=root,
        need_y_above=aa < 0,
    )


def gaplimit(k, p, q, e):
    f = lambda u: bound(k, p, q, e, U=u)["excess"]
    return brentq(f, 630.0000001, 685.0) - 630 if f(685.0) < 0 else np.inf


def plotlimit(k, q, e):
    f = lambda p: bound(k, p, q, e)["excess"]
    return q - brentq(f, 410, q)


def verify():
    for t in [606.0, 630.0, 632.0]:
        assert phi(t, 630.0) >= 0
    # formation line with limiting C/T curvature attains the bound.
    h = lambda T: -1234.0 + 2.1 * T + 100 * phi(T, 630.0)
    r = (h(632.0) - h(630.0)) + (h(606.0) - h(630.0)) / 12.0
    assert abs(r / (phi(632.0, 630.0) + phi(606.0, 630.0) / 12.0) - 100) < 1.0e-9


def audit():
    verify()
    rows = []
    for k in MODELS:
        for p, q in [(466, 477), (468, 478)]:
            for j, xe in [("pure", None), ("plot", pixel(510))]:
                for d in [0, 1, 2, 3, 4, 5, 6]:
                    u = p + d
                    v = q - d
                    if u >= v:
                        u = v = (p + q) / 2
                    ee = None if j == "pure" else pixel(510 + d)
                    for T in [631, 632, 633, 634, 635, 637]:
                        rec = bound(k, u, v, ee, U=T)
                        if T == 632 and u < v:
                            rec.update(
                                gap_limit=gaplimit(k, u, v, ee),
                                px_limit=plotlimit(k, v, ee),
                            )
                        rows.append(dict(variant=j, reading=p, pixels=d, **rec))
    z = pd.DataFrame(rows)
    z.to_csv(OUT / "diagram_heat.csv", index=False)
    a = z[(z.U == 632) & z.pixels.isin([0, 3, 4])]
    print(
        a[
            [
                "model",
                "reading",
                "variant",
                "pixels",
                "Cp_required",
                "excess",
                "gap_limit",
                "px_limit",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    # Compare eutectic and first peritectic x with the unmodified terminal phases.
    shapes = []
    for k, m in MODELS.items():
        for t, name, p in [(606, "L", 510), (647, "C", 421), (719, "C", 369)]:
            x = terminal(k, t, name)
            shapes.append(
                dict(
                    model=k,
                    T=t,
                    solid=name,
                    x=x,
                    plot=pixel(p),
                    dx=x - pixel(p),
                    px_error=px(x) - p,
                    other=c.ps.drives("LC", "Cl", mu(k, t, x), t)["LC"],
                )
            )
    pd.DataFrame(shapes).to_csv(OUT / "terminals.csv", index=False)


if __name__ == "__main__":
    audit()
