"""Translate a measured EMF conditionally and compare to phase data, both thermal examples and mobility."""

from local import np, pd, R, parent, pure, drive, root, brentq, OUT
from emfsize import make, cases, kV, U, r
from basin_curve import curve
from positive import rows_for_grid
from jointproof import extreme
from unknown import rows, splits, listing, make as mk, upper
from basinproof import P
from scipy.integrate import quad
from math import log, exp
import json


def model(name):
    if name in ("ideal", "sp", "cal", "mol"):
        return lambda x: drive(r, 1, x, U, name) - pure(r, 1, U)
    if name == "basin":
        f = curve()
        return lambda x: model("cal")(x) + f(x)[0][1]
    if name == "joint":
        sol = json.loads((OUT / "jointproof.json").read_text())["solution"]
        h, g = [sol[k] for k in ["h", "g"]]
        y = (
            np.r_[h["start"], h["slopes"], 0.0] * 1000 / U
            + np.r_[g["start"], g["slopes"], 0.0]
        )
        return lambda x: log(x) + rows_for_grid(np.array(h["knots"]), x)[1] @ y
    raise ValueError(name)


def model_rows():
    rows = []
    for k in ["ideal", "sp", "mol", "cal", "basin", "joint"]:
        f = model(k)

        def V(z):
            return f(1.0 - z) * kV

        def eps(z):
            return np.interp(z, [0.0323, 0.053, 0.057], [0.17, 0.099, 0.092])

        def mobile(z):
            # Integration by parts against monotone LiCl potential and piecewise smooth weights
            p = np.array([0.0, 0.0323, 0.053, 0.057])
            a = p[p < z]
            t = np.r_[a, z]
            gain = (1 - (1 - z) * eps(z)) * V(z)
            for u, v in zip(t, t[1:]):
                b = (eps(v) - eps(u)) / (v - u)
                gain -= quad(
                    lambda s: V(s) * (eps(s) - (1 - s) * b),
                    u,
                    v,
                    limit=120,
                    epsabs=1.0e-8,
                )[0]
            return gain

        y = V(0.05)
        u = mobile(0.05)
        rows.append(
            dict(
                model=k,
                direct=y,
                ratio=-1.74 / y,
                shift=-1.74 - y,
                mobile=u,
                mobile_gain=u / y,
                mobile_shift=-1.74 - u,
                x=1 - brentq(lambda z: V(z) + 1.74, 0.001, 0.10),
                x_mobile=1 - brentq(lambda z: mobile(z) + 1.74, 0.001, 0.05),
                high=V(0.045),
                low=V(0.055),
                D=-f(0.95),
                Tm=root(r, 1, 0.95, k, 0.0) if k not in ["joint", "basin"] else None,
            )
        )
    return pd.DataFrame(rows)


def limits():
    a = []
    for k in ["mol", "sp", "cal"]:
        for L in [24.0, 50.0, 100.0, 300.0, 600.0, 800.0]:
            for split in list(splits(P, 2.0)):
                con = rows(r, split, k, 2.0)
                x = 0.95
                o = mk(r, x, k, L, con)
                y = o.value(x, 1)
                z = o.solve(-y, 1.0e-10)
                if not z.solved:
                    continue
                u = upper(con, x, L, [(1, 1)], o.multipliers[1:])
                v = o.solve(y, 1.0e-10)
                assert v.solved
                b = upper(con, x, L, [(1, -1)], o.multipliers[1:])
                a.append(
                    dict(
                        model=k,
                        L=L,
                        n=sum(1 - i for v, i in split),
                        top=(model(k)(x) + u) * kV,
                        bottom=(model(k)(x) - b) * kV,
                        slack=u + z.obj,
                    )
                )
    for L in (12.0, 24.0, 50.0, 100.0, 300.0, 500.0):
        hi, _ = extreme(0.95, 1, 1, U, L)
        lo, _ = extreme(0.95, 1, -1, U, L)
        a.append(
            dict(
                model="joint",
                L=L,
                n=8,
                top=(hi - pure(r, 1, U)) * kV,
                bottom=(-lo - pure(r, 1, U)) * kV,
            )
        )
    return pd.DataFrame(a)


def shapes():
    rows = []
    for f, o, dx, h, dt in cases():
        v = make(mob=f, offset=o, dx=dx, bound=h, dt=dt)
        a, b, d, t = v.z, v.w, v.d, v.delta
        m1 = -log(1 - a)
        m2 = -log(1 - b)
        k1 = 2 * (d - m1) / a**2
        k2 = 2 * (d + t - m2) / b**2
        L = (k2 - k1) * 1.5 / (b - a)
        d0 = k1 - 2 * a * L / 3
        # exact derivative minimum on positive axis bounded by AM-GM for a positive L
        lower = 2 * np.sqrt(L) + 1 + d0
        q = a / b
        y24 = m1 + q * q * (d + t - m2 - 24 * (b - a) * b * b / 3)
        power = (1.0 / (841.15 + dt) - 1.0 / U) / R
        h24 = (
            pure(r, 1, 841.15 + dt) - m2 - b * b * (k1 / 2 + 24 * (b - a) / 3)
        ) / power
        # if the permitted comparison with a heat offset is weaker than monotonicity, set aside
        rows.append(
            dict(
                f=f,
                offset=o,
                dx=dx,
                H=h,
                dt=dt,
                z=a,
                w=b,
                d=d,
                jump=t,
                m=d / m1,
                M=t / (m2 - m1),
                L=L,
                k0=d0,
                mean_a=k1,
                mean_b=k2,
                stability=lower,
                required_24=f * kV * y24 - 1.74,
                minH24=h24,
            )
        )
    return pd.DataFrame(rows)


def run():
    d = model_rows()
    print(d.round(4).to_string(index=False))
    d.to_csv(OUT / "emf.csv", index=False)
    a = limits()
    print(a.query("L<=24").round(4).to_string(index=False))
    a.to_csv(OUT / "emf_bounds.csv", index=False)
    q = shapes()
    q.to_csv(OUT / "emf_shape.csv", index=False)
    print(
        q[["f", "offset", "dx", "H", "dt", "L", "stability", "required_24", "minH24"]]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
