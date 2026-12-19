"""Necessary conditions from solids. No parameter estimates enter the model."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy, rel_entr
from base28 import R, save
from assembly import Mix, MONO, METHODS
from competition import Crust, conf
from phase_reference import fusion
from old_edges import old
from solid import curve

LEFT = 703.15
MID = 713.15
RIGHT = 723.15
X = np.array([0.4, 0.325, 0.275])
YMIN = X[1] / (1 - X[0])
OMEGA = 2500.0
N = np.array([0.21, 0.05, 0.74])


def formation(c, t):
    s = c.standard(t)
    return (s[0] + s[1]) / 2 - s[2]


def mu_s(y, t, omega=OMEGA):
    return R * t * np.array([np.log(y), np.log1p(-y)]) + omega * np.array(
        [(1 - y) ** 2, y * y]
    )


def required_y(f, t, omega=OMEGA):
    if f >= 0 or omega >= 2 * R * t:
        raise ValueError(f, omega)
    return brentq(lambda y: mu_s(y, t, omega)[1] - 2 * f, 1.0e-12, 1 - 1.0e-10)


def limit(c):
    # Since d(f/T)/dT=-H/T², H>=0 and d(omega/T)/dT<0 alone
    # do not suffice to show y is increasing. See bound below.
    a, b, d = formation(c, np.array([LEFT, MID, RIGHT])).T
    if c.middle in ("PS", "MP25"):
        p = curve(3)
        mask = (p.x[:-1] < RIGHT) & (p.x[1:] > LEFT)
        ds = p.derivative().c[:, mask]
        cp = max(abs(p.derivative(2).c[:, mask]).flat) * RIGHT
        # Only derivative coefficients of the harmonic term. Added linear alignment.
        lim = ds.max() + c.edge.alignment()[1]
        assert lim < 0
    elif c.middle == "zero":
        lim = a[0] / LEFT
        cp = 0.0
    else:
        # both pure fusion |Cp| below 80 each by triangle bound on this interval
        # linear SP carried and A4 drives have zero Cp. f''=-Cp/T
        cp = 80.0
        lim = (b[0] - b[1]) / MID + 10 * cp / LEFT
    assert lim < 0
    # More negative formation and lower RT increase the required y.
    bound = required_y(d[0] - 0.01, LEFT)
    # dy/dT positive if 2H > Omega*y²
    hlo = b[1] - 10 * cp
    monotone = 2 * hlo > OMEGA * bound**2
    cap = required_y(d[0] - 0.01, RIGHT) if monotone else bound
    w = required_y(b[0], MID)
    need = mu_s(YMIN, MID)[1] / 2
    spin = mu_s(YMIN, LEFT, 2 * R * LEFT)[1] / 2
    omega = (2 * b[0] - R * MID * np.log1p(-YMIN)) / YMIN**2
    return [
        a[0],
        b[0],
        d[0],
        b[1],
        lim,
        hlo,
        w,
        (1 - X[0]) * w,
        monotone,
        cap,
        (1 - X[0]) * cap,
        need,
        omega,
        2 * R * MID,
        spin,
        d[0] - spin,
    ]


def variants():
    for ref in ("SP", "D"):
        for name in (*MONO, "classic"):
            m = Mix("LKR", name) if name != "classic" else Mix("LKR", size="classic")
            for middle in ("carry", "fixed", "PS", "MP25", "zero", "A4"):
                c = Crust(m, ref, middle=middle)
                yield [name, ref, middle, *limit(c)]


def exclusion():
    # Each T is below the historical KR marker. Show that even the best
    # admissible homogeneous solid has negative drive at both liquid endpoints
    # and throughout the enclosing box for all higher T. See proof.md.
    for system, event, _, _, x, t, dx, dt in old():
        if (system, event) != ("KR", "upper") or abs(x - 0.5) > 0.01:
            continue
        for ref in ("SP", "D"):
            for gap in (15.0, 25.0, 35.0, 50.0):
                for omega in (5500.0, 7500.0, 9000.0, 11690.0, 13500.0):
                    # For large omega, use the 5500/7500/9000 witnesses as applicable.
                    a = t - dt - gap
                    c = Crust(Mix("KR"), ref, "none")
                    data = np.array([[x - dx, 1 - x + dx], [x + dx, 1 - x - dx]])
                    mu = c.prepare(data)(a)
                    p, q = mu.max(axis=0)
                    assert omega < 2 * R * a

                    def eq(y):
                        return (
                            R * a * (np.log(y) - np.log1p(-y))
                            + omega * (1 - 2 * y)
                            - (p - q)
                        )

                    y = brentq(eq, 1.0e-10, 1 - 1.0e-10)
                    bound = q + y * (p - q) - R * a * conf(y) - omega * y * (1 - y)
                    yield ref, x, t, dx, dt, gap, a, omega, p, q, y, bound


def substitution(c, t, y):
    # Ideal substitution on the non-Li sublattice of a hypothetical AB crystal.
    v = mu_s(y, t)
    f = formation(c, t)[0]
    q = -np.expm1((v[1] - 2 * f) / (R * t))
    # q is the K proportion on the non-Li sublattice.
    k = (v[0] - R * t * np.log(q)) / 2 if q > 0 else np.nan
    m = (y * (1 - X[0]) - X[1]) / (y - q)
    return q, k, m


def sub_limits():
    for ref in ("SP", "D"):
        for mid in ("carry", "PS", "zero", "fixed"):
            c = Crust(Mix("LKR"), ref, middle=mid)
            for t in (LEFT, MID, RIGHT):

                def eq(y):
                    return substitution(c, t, y)[2] - X[0]

                b = brentq(eq, YMIN, 0.85)
                for y in (YMIN, 0.55, 0.575, 0.6, b):
                    q, k, m = substitution(c, t, y)
                    yield [ref, mid, t, y, q, k, X[0] - m, 2 * m, 1 - X[0] - m]


def temp_obstruction(m, ref, x, t):
    p = Crust(m, ref, "none")
    z = p.prepare(x)(t)[:3]
    fusion0 = np.array([fusion(i, t, ref)[0] for i in m.ids])
    y = x[1] / (1 - x[0])
    mu = np.r_[0.0, mu_s(y, t)]
    change = mu - z
    product = np.prod(x) * (1 / x - 2)
    pure = x @ fusion0 + R * t * sum(xlogy(x, x))
    solid = x @ mu
    allowed = solid - pure
    g = m.build(x).bulk(t)[0]
    assert abs(allowed - g - x @ change) < 1.0e-7
    # Exact witnesses on specified edges. No search for an interior direction.
    q = np.array([[0.0, 0.6, 0.4], [0.2, 0.0, 0.8], [0.8, 0.2, 0.0]])
    b = m.build(q).bulk(t)[0] + q @ (fusion0 - mu) + R * t * xlogy(q, q).sum(axis=1)
    ratio = b / (R * t * rel_entr(q, x).sum(axis=1))
    return [
        y,
        *z,
        *mu,
        *change,
        *product,
        pure,
        solid,
        allowed,
        g,
        g - allowed,
        *b,
        *ratio,
    ]


def obstructions():
    for k, x, t0 in [("LKR", X, MID), ("NKR", N, 894.15)]:
        for ref in ("SP", "D"):
            for law in (*MONO, "classic") if k == "LKR" else ("vector",):
                for method in METHODS:
                    m = (
                        Mix(k, law, method)
                        if law != "classic"
                        else Mix(k, method=method, size="classic")
                    )
                    for t in (t0 - 10, t0, t0 + 10):
                        yield [k, ref, law, method, t, *temp_obstruction(m, ref, x, t)]


def main():
    save(
        "solid_bound",
        "law ref middle f703 f713 f723 H713 slope_upper Hlow y xKmax monotone y_upper xK_upper f_needed omega_needed_at_ymin omega_max f_convex_max slack",
        variants(),
    )
    save(
        "binary_obstacle",
        "ref x T dx dt stress lower_T omega upper_K upper_R y drive_upper",
        exclusion(),
    )
    save(
        "substitute",
        "ref middle T yK_rock yK_AB hypothetical_f_LK amount_L amount_AB amount_KR",
        sub_limits(),
    )
    save(
        "edge_obstacle",
        "sys ref law method T yK mu1 mu2 mu3 target1 target2 target3 change1 change2 change3 v1 v2 v3 pure solid max_Gex Gex deficit D1 D2 D3 curvature1 curvature2 curvature3",
        obstructions(),
    )


if __name__ == "__main__":
    main()
