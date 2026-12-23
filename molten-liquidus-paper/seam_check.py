"""Reconstruct the SEAM contributions independently of the calculator's derivatives.

Check Table 2, the eutectic constraints and Eqs. 9, 10, 10a and 11.
Run from the paper directory with python seam_check.py.
"""

from math import exp, isclose, log
from pathlib import Path

from scipy.integrate import quad
from calculator import liquid as calc

R = calc.R
# Ionic radii in angstroms and Born exponents, page S4.
IONS = dict(
    Li=(0.76, 5),
    Na=(1.02, 7),
    K=(1.38, 9),
    Rb=(1.52, 10),
    Cs=(1.67, 12),
    F=(1.33, 7),
    Cl=(1.81, 9),
)


def table_values():
    """Read the three numerical columns directly from the manuscript source."""
    source = Path(__file__).with_name("manuscript.tex").read_text()
    table = source.split(r"\label{forms}", 1)[1].split(r"\end{tabular}", 1)[0]
    values = {}
    for line in table.splitlines():
        if line.count("&") == 4 and not line.startswith("Mixture"):
            pair, _, strain, gamma0, gamma = line.split("&")
            values[pair.strip()] = (
                float(strain),
                float(gamma0),
                float(gamma.split("\\")[0]),
            )
    if len(values) != len(calc.LIQUIDS):
        raise ValueError("Missing or duplicate mixture in Table 2")
    return values


def check(a, b, tol=2e-10):
    if not isclose(a, b, abs_tol=tol, rel_tol=0):
        raise ValueError((a, b, tol))


def strain(key, p):
    anion = key.split("-")[1]
    radius, n = IONS[anion]
    terms = []
    for salt in p["salts"]:
        r, m = IONS[salt.removesuffix(anion)]
        length = (radius + r) / 0.529177210903
        k = 1.74756 * 2625499.64 * ((n + m) / 2 - 1) / (4 * length**3)
        terms.append((k, length))
    (ka, la), (kb, lb) = terms
    energy = []
    for j in range(5):
        a, b = j * ka, (4 - j) * kb
        length = (a * la + b * lb) / (a + b)
        energy.append((a * (length - la) ** 2 + b * (length - lb) ** 2) / 2)
    return 4 * (energy[1] + energy[3]) - 6 * energy[2]


def projected(u, x, c):
    # Eq. S5. A centered difference avoids using the analytic derivative in liquid.py.
    def w(y):
        return u(y) / (y * (1 - y))

    h = 1e-5
    derivative = (w(c - 2 * h) - 8 * w(c - h) + 8 * w(c + h) - w(c + 2 * h)) / (12 * h)
    return x * (1 - x) * (w(x) - w(c) - (x - c) * derivative)


def entropy_term(key, p, x, gamma):
    c = p["x_e"]
    z, zc = x * (1 - x), c * (1 - c)
    if key == "LK-Cl":
        v = 106 * gamma * (x - c) ** 2 / zc
        k = 2 * (1 + v) ** 2 / (2 + v)
        return -(gamma - 1) * z * v / (106 * gamma * zc * 2 * k)
    if key == "NR-F":
        a, b = p["distance_angstrom"]
        degree = c * 4.5 + (1 - c) * 6.2
        n = 1 + degree * (1 + (degree - 1) + (degree - 1) ** 2)
        g = p["factor_ceiling"]
        v = (
            n
            * g
            / zc
            * ((x - c) * (c * a**3 + (1 - c) * b**3) / (x * a**3 + (1 - x) * b**3)) ** 2
        )
        integral = quad(lambda u: exp(-v * u * u / 2), 0, 1, epsabs=1e-13)[0]
        return -(1 - gamma / g) * z * log(integral) / (n * zc)
    if key == "NC-F":
        a, b = p["distance_angstrom"]
        degree = 4.5 * c + 5.7 * (1 - c)
        n = 1 + degree + degree * (degree - 1) + degree * (degree - 1) ** 2
        chi = n * (x - c) ** 2 / zc
        return z * log(1 + chi / (1 + chi)) / (n * zc) - 3 * log(b / a) * projected(
            lambda y: (1 - y) * y**27, x, c
        )
    return 0.0


def main():
    table = table_values()
    for key, p in calc.LIQUIDS.items():
        row = table["--".join(p["salts"])]
        c, t = p["x_e"], p["T_e"]
        lam = strain(key, p)
        check(lam, p["strain"], 1e-8)
        h, s = calc.energetic_terms(p, calc.Jet(c, 1))
        gamma = 1 + c * (1 - c) * (h.h / t - s.h) / R
        state = calc.state(key, c, t)
        for drive in state["liquid_minus_solid_J_mol"]:
            check(drive, 0, 1e-7)
        sp_h, sp_s = (calc.poly(p[v], calc.Jet(c, 1)) for v in ["H", "S"])
        sp_factor = 1 + c * (1 - c) * (sp_h.h / t - sp_s.h) / R
        for actual, printed, tol in zip(
            (lam, sp_factor, state["Gamma"]), row, (0.005, 0.0005, 0.0005)
        ):
            check(actual, printed, tol)
        for x in (0, c, 1):
            f = calc.correction(key, calc.Jet(x, 1))
            check(f.v, 0)
            if x == c:
                check(f.d, 0)
        for x in [0.05, c, 0.3, 0.4, 0.5, 0.6, 0.85, 0.95]:
            f = entropy_term(key, p, x, gamma)
            check(f, calc.correction(key, calc.Jet(x, 1)).v)
            z = x * (1 - x)
            ep = 0.0
            if key == "LK-Cl":
                w = p["width"]
                ep = (
                    p["exchange"]
                    * z
                    * quad(lambda y: exp(-0.5 * ((y - c) / w) ** 2), c, x)[0]
                )
            hmix = sum(a * x**i for i, a in enumerate(p["H"])) + lam * z * (x - c) ** 2
            sex = sum(a * x**i for i, a in enumerate(p["S"])) - R * (ep + f)
            for temp in [p["T_min"], t, 1300]:
                state = calc.state(key, x, temp)
                check(hmix, state["H_mix_J_mol"], 1e-7)
                check(sex, state["S_ex_J_mol_K"], 1e-8)
                ideal = R * temp * (x * log(x) + (1 - x) * log(1 - x))
                check(ideal + hmix - temp * sex, state["G_mix_J_mol"], 1e-6)
        print(key, "SEAM Table 2 verified", row)


if __name__ == "__main__":
    main()
