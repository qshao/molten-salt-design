"""Check supporting-plane bounds on manufactured equilibrium systems, including nonstoichiometric solids."""

from local import np, pd, OUT
from scipy.integrate import quad
from scipy.optimize import linprog
from math import log


def fraction(y, x, Z):
    # maximum fraction of x in y, with remainder in reference cell
    a = linprog(
        np.r_[-1.0, np.zeros(len(Z))],
        A_eq=np.vstack([x, Z]).T,
        b_eq=y,
        bounds=(0.0, None),
    )
    assert a.success
    return a.x[0]


def integrals(e, b, Z, T, A, U, ce, cb):
    p = 1.0 / fraction(e, b, Z)
    w = fraction(b, e, Z)
    d = 1.0 - T / U
    j = T / A - T / U
    k = p * d - w * (d - j)

    def f(t):
        a = p * (1 / t - 1 / U) - w * max(0.0, 1 / t - 1 / A)
        s = max(0.0, 1 / A - 1 / t)
        assert a >= -1e-12
        return T * (a * ce(t) + s * cb(t))

    return p, w, k, j, quad(f, T, U, points=[A], epsabs=1.0e-8)[0]


def case(rng, n):
    # neutral clusters form the vertices of a random composition simplex
    Z = 0.60 * np.eye(n) + 0.40 * rng.dirichlet(np.ones(n), n)
    f = rng.dirichlet(np.ones(n) * 2.0)
    g = 0.3 * rng.dirichlet(np.ones(n) * 2.0) + 0.7 * f
    e = f @ Z
    b = g @ Z
    T = rng.uniform(550.0, 900.0)
    U = T + rng.uniform(250.0, 500.0)
    A = T + (U - T) * rng.uniform(0.15, 0.85)
    # crystalline free energies are zero at all temperatures in this limiting toy.
    # Liquid at T = small positive curvature around e. Uniform tangent zero at e.
    # Enthalpy at T and Cp are affine. Both phases individually concave in T.
    h = rng.uniform(14000, 30000, n)
    c = rng.uniform(45.0, 90.0, n)
    q = rng.uniform(0.0, 0.02, n)

    def cp(t):
        return c + q * (t - T)

    def H(t):
        return h + (t - T) * c + q * (t - T) ** 2 / 2

    def S(t):
        return h / T + (c - q * T) * log(t / T) + q * (t - T)

    def L(t, x):
        return (H(t) - t * S(t)) @ x + t * 0.25 * np.dot(x - f, x - f)

    def support(t, x):
        return (
            H(t)
            - t * S(t)
            + t * 0.25 * (2 * (x - f) - np.dot(x - f, x - f) - 2 * np.dot(f, x - f))
        )

    assert abs(L(T, f)) < 1.0e-8
    for t, x in [(A, g), (A, f), (U, g), (U, f)]:
        s = support(t, x)
        assert max(s) < 0 and abs(x @ s - L(t, x)) < 1.0e-8
    p, w, k, j, v = integrals(
        e, b, Z, T, A, U, lambda t: f @ cp(t), lambda t: g @ cp(t)
    )
    assert abs(p - max(g / f)) < 1.0e-8 and abs(w - min(g / f)) < 1.0e-8
    m = k * (f @ h) + v - j * (g @ H(U))
    test = (w * L(A, f) - L(A, g)) * T / A + (L(U, g) - p * L(U, f)) * T / U
    assert m >= -1.0e-7 and abs(m - test) < 1.0e-7
    p, w, k, j, v = integrals(
        e, e, Z, T, A, U, lambda t: f @ cp(t), lambda t: f @ cp(t)
    )
    same = abs(k * (f @ h) + v - j * (f @ H(U)))
    assert same < 1.0e-7
    return dict(n=n, margin=m, error=abs(m - test), same=same)


def run():
    rng = np.random.default_rng(79132)
    df = pd.DataFrame([case(rng, n) for n in (2, 3, 4, 5) for _ in range(100)])
    print(df.agg({"margin": "min", "error": "max", "same": "max"}))
    df.to_csv(OUT / "cyclecheck.csv", index=False)


if __name__ == "__main__":
    run()
