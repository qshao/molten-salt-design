"""Numerical and regression checks. Run with python -m unittest -v."""

import unittest
from dataclasses import replace
import numpy as np
from numpy.testing import assert_allclose as close
from scipy.optimize import minimize, linprog
from scipy.integrate import quad
from scipy.special import softmax

from probe import R, FLINAK, LI_K, A, data, scenarios
from sharing import CENTRAL
from population import (
    CASES,
    FIXED,
    TILT,
    RELAX,
    DENS,
    STATIC,
    MEAN,
    SUPPORT,
    P,
    CENTER,
    reference,
    GAP,
    TSTAR,
    ETA,
    BASE,
    VAR,
)
from model import state
from environment import (
    VARIANTS,
    WEIGHT,
    ANCHOR,
    ANCHOR_ADD,
    ANCHOR_T,
    distribution,
    spin_limit,
)
from phase import (
    edge,
    liquidus,
    drive,
    ternary_root,
    binary_root,
    BINARIES,
    NOMINAL,
    ASSAY,
    heat_fusion,
)
from intervals import system, allowed, evalpoly, threshold
from oscillation import kernels, pack, bounds
from response import pair_witness
import evaluate
import scenario
import scenario_shapes as curves
import tail
from robust import rows
from heavy_transfer import function, prior, drives, rules
from transfer_limits import caloric, phase_checks, constrain
from activity import nist_na
from historical import assessment


def derivative(fn, u, h):
    return (fn(u - 2 * h) - 8 * fn(u - h) + 8 * fn(u + h) - fn(u + 2 * h)) / (12 * h)


ALL = (*CASES, *VARIANTS)
X = np.array([[0.15, 0.32, 0.53], [0.71, 0.2, 0.09], [0.36, 0.59, 0.05]])
LK = (0, 2)


class Thermodynamics(unittest.TestCase):
    def test_parent(self):
        for x in [*X, NOMINAL, *np.eye(3), edge(0.76, LK)]:
            for t in [732.9, 928.0, 1360.0]:
                g, h, c, mu = FLINAK.values(x, t)
                a = state(x, t)
                close([g, h, c], [a.g, a.h, a.cp], atol=1.0e-10)
                close(mu, a.mu, atol=1.0e-10)

    def test_parameters(self):
        self.assertEqual(FLINAK.count, 10)
        self.assertTrue(all(v.count <= 10 for v in ALL))
        self.assertEqual(len({v.name for v in ALL}), len(ALL))
        self.assertEqual(replace(FIXED, motif=False).count, 9)
        with self.assertRaises(ValueError):
            replace(ANCHOR, base=RELAX)
        with self.assertRaises(ValueError):
            replace(ANCHOR, base=TILT)
        with self.assertRaises(ValueError):
            replace(DENS, relax=True)

    def test_invalid(self):
        for x in [[], [[0.4, 0.6]], 0.0, [1, -1, 1], [1.0, np.nan, 0], [0.5, 0.2, 0.2]]:
            with self.assertRaises(ValueError):
                state(x, 900.0)
        for t in [0, -1.0, 731.0, np.nan, [900.0], 1361.0]:
            with self.assertRaises(ValueError):
                state(NOMINAL, t)
        with self.assertRaises(ValueError):
            state(NOMINAL, -1.0, extrapolate=True)

    def test_homogeneity(self):
        x = np.vstack([X, *np.eye(3), edge(0.2, LK)])
        for m in ALL:
            with self.subTest(model=m.name):
                a = state(x, 984.0, m)
                close(np.sum(x * a.mu, axis=1), a.g, atol=2.0e-9)
                close(np.sum(x * a.partial_h, axis=1), a.h, atol=2.0e-9)
                close((a.xx @ x[..., None]), 0.0, atol=2.0e-9)
                close(a.xx, a.xx.swapaxes(-1, -2), atol=2.0e-9)
                close(np.stack([a.g, a.h, a.cp])[:, 3:6], 0.0, atol=1.0e-9)

    def test_amount_derivatives(self):
        for m in ALL:
            with self.subTest(model=m.name):
                a = state(X, 965.0, m)
                for i, d in enumerate(np.eye(3)):

                    def fn(e):
                        n = X + e * d
                        t = np.sum(n, axis=1)
                        v = state(n / t[:, None], 965.0, m)
                        return np.column_stack([v.g * t, v.h * t, v.mu])

                    fd = derivative(fn, 0.0, 1.0e-4)
                    close(
                        fd,
                        np.column_stack([a.mu[:, i], a.partial_h[:, i], a.xx[:, i]]),
                        atol=8.0e-7,
                        rtol=1.0e-9,
                    )

    def test_thermal_derivatives(self):
        for m in ALL:
            for t in [786.0, 1121.0]:
                with self.subTest(model=m.name, T=t):
                    v = state(X, t, m)

                    def fn(u):
                        a = state(X, u, m)
                        return np.column_stack([a.g / u, a.h, a.mu / u])

                    fd = derivative(fn, t, 0.10)
                    close(fd[:, 0] * (-t * t), v.h, atol=5.0e-7)
                    close(fd[:, 1], v.cp, atol=5.0e-8)
                    close(fd[:, 2:] * (-t * t), v.partial_h, atol=5.0e-7)

    def test_insertion(self):
        for m in [FIXED, RELAX, TILT, ANCHOR, ANCHOR_ADD]:
            for x in [
                np.array([0.0, 0.3, 0.7]),
                np.array([0.4, 0.6, 0.0]),
                edge(0.1, LK),
            ]:
                i = x.argmin()
                for t in [851.0, 1234.0]:
                    a = state(x, t, m)

                    def fn(e):
                        n = x + np.eye(3)[i] * e
                        v = state(n / (1 + e), t, m)
                        return v.g * (1 + e)

                    step = 2.0e-6
                    approx = (4 * (fn(step) - a.g) - (fn(2 * step) - a.g)) / (2 * step)
                    close(approx, a.mu[i], atol=1.0e-5)

    def test_equimolar_and_anchor(self):
        for t in (732.9, ANCHOR_T, 1030.0, LI_K.j, 1360.0):
            for m in VARIANTS:
                a = state(edge(0.5, LK), t, m)
                close([a.g, a.h, a.cp], LI_K.values(t), atol=2.0e-9)
            a, b = state(X, t, ANCHOR), state(X, t, WEIGHT)
            for item in ("h", "cp", "partial_h"):
                close(getattr(a, item), getattr(b, item), atol=1.0e-9)
        for item in ("g", "mu", "xx"):
            close(
                getattr(state(X, ANCHOR_T, ANCHOR), item),
                getattr(state(X, ANCHOR_T, FIXED), item),
                atol=2.0e-9,
            )

    def test_critical_face(self):
        t = LI_K.j
        for h in [0.0, 1.0e-18, 1.0e-13, 0.0003381334683899509, 0.01, 50.0]:
            for dt in [0.0, -0.01, 0.01]:
                m, y, v, d = spin_limit(t + dt, h, t)
                self.assertGreater(d, 0.0)
                close(np.tanh(y), m, atol=1.0e-14)
            if 0 < h <= 1.0e-13:
                close(spin_limit(t, h, t)[0], (3 * h / t) ** (1 / 3), rtol=1.0e-8)
        for m in [ANCHOR, WEIGHT, ANCHOR_ADD]:
            v = state(edge(np.r_[0.0, 1.0e-12, 1.0e-9, 0.998, 1.0], LK), t, m)
            self.assertTrue(np.all(np.isfinite(v.xx)))
            self.assertLess(abs(v.h[1]), 1.0e-6)
            self.assertGreater(min(v.cp), -1.0e-9)

    def test_gibbs_helmholtz_integral(self):
        for m in (RELAX, ANCHOR, TILT):
            x = X[0]

            def fn(t):
                return state(x, t, m).h / t**2

            t, s = 737.0, 1330.0
            close(
                quad(fn, t, s, epsabs=1.0e-10)[0],
                state(x, t, m).g / t - state(x, s, m).g / s,
                atol=1.0e-9,
            )


class Counts(unittest.TestCase):
    def test_tangent(self):
        a, d, dd, *_ = reference(TSTAR, TILT)
        close(a, MEAN)
        close(d, reference(TSTAR, DENS)[1])
        close(d, VAR * GAP / TSTAR)
        for t in [790.0, 1240.0]:
            u, v, w, *_ = reference(t, TILT)
            for k, expected in enumerate((v, w)):
                close(
                    derivative(
                        lambda e: reference(t * np.exp(e), TILT)[k], 0.0, 1.0e-4
                    ),
                    expected,
                    atol=1.0e-8,
                )

    def test_path_counts(self):
        for m in VARIANTS:
            t = 980.0
            n, q = distribution(t, m)
            self.assertTrue(np.all(q[0] > 0))
            close(q.sum(axis=1), [1, 0, 0], atol=1.0e-12)
            for k in [0, 1]:
                close(
                    derivative(
                        lambda e: distribution(t * np.exp(e), m)[1][k], 0.0, 1.0e-4
                    ),
                    q[k + 1],
                    atol=1.0e-9,
                )
        n, q = distribution(TSTAR, ANCHOR)
        close(n @ q[0], (MEAN + VAR / MEAN)[[0, 2]].sum() - 2)
        self.assertEqual(list(n), list(range(6, 14)))

    def test_variational_minimum(self):
        # Direct probability minimization with no shared moment solver. This
        # optimizes the *internal state*, never the ten model coefficients.
        for m in [RELAX, STATIC]:
            for x, t in [(NOMINAL, 811.0), (X[1], 1111.0)]:
                p = P * np.exp(m.gap[:, None] * CENTER * (1 / TSTAR - 1 / t))
                p = p / p.sum(axis=-1, keepdims=True)
                q = [a[a > 0] for a in p]
                z = [SUPPORT[a > 0] for a in p]
                idx = np.cumsum([len(a) - 1 for a in q])[:-1]
                ij = [(0, 1), (0, 2), (1, 2)]

                def evaluate(a):
                    r = [
                        softmax(np.r_[u, 0.0] + np.log(pr))
                        for pr, u in zip(q, np.split(a, idx))
                    ]
                    means = np.array([b @ n for b, n in zip(r, z)])
                    w = (BASE * means / MEAN) ** ETA
                    g = sum(
                        2 * x[i] * x[j] * (w[i] + w[j]) * pair.values(t)[0]
                        for (i, j), pair in zip(ij, FLINAK.pairs)
                    ) / (w @ x)
                    kl = sum(v * (b @ np.log(b / y)) for v, b, y in zip(x, r, q))
                    return g / (R * t) + kl, means

                sol = minimize(
                    lambda a: evaluate(a)[0],
                    np.zeros((P > 0).sum() - 3),
                    method="BFGS",
                    tol=1.0e-8,
                )
                val, mean = evaluate(sol.x)
                actual = state(x, t, replace(m, motif=False))
                close(mean, actual.z, atol=3.0e-6)
                close(val * R * t, actual.g, atol=5.0e-8, rtol=1.0e-12)
                self.assertTrue(
                    actual.release >= 0
                    and actual.penalty >= 0
                    and actual.min_stiffness > 0
                )
                self.assertLessEqual(val, evaluate(sol.x * 0)[0] + 1.0e-13)


class Independent(unittest.TestCase):
    def test_scenario(self):
        x = np.array([0.082, 0.2, 0.84])
        for m in CASES:
            h, mu = scenario.binary(x, 1012.0, m, CENTRAL)
            z = state(edge(x, LK), 1012.0, m)
            close(h, z.h, atol=1.0e-9)
            close(mu, z.mu[:, [0, 2]], atol=1.0e-9)

    def test_fast_values(self):
        for m in tail.CASES:
            for t in (826.0, 1176.0):
                z = state(X, t, m)
                h, mu = evaluate.value(X, t, CENTRAL, m)
                close(h, z.h, atol=2.0e-9)
                close(mu, z.mu, atol=2.0e-9)

    def test_boundary(self):
        for m in (FIXED, ANCHOR, WEIGHT, TILT, RELAX):
            for pair in BINARIES:
                f, t = binary_root(pair, m)
                x = edge(f, pair)
                close(drive(x, t, m)[list(pair)], 0, atol=2.0e-8)
                close(liquidus(x, m), t, atol=1.0e-5)
            x, t = ternary_root(m)
            close(drive(x, t, m), 0.0, atol=2.0e-8)
            self.assertGreater(heat_fusion(x, t, m), 0.0)

    def test_root_grid(self):
        _, pars = scenarios()
        for m in (FIXED, WEIGHT, ANCHOR, ANCHOR_ADD, TILT):
            x, t = ternary_root(m)
            r, h = tail.root3(tuple(v[220:221] for v in pars), m)
            close(r, t, atol=1.0e-6)
            close(h, heat_fusion(x, t, m), atol=1.0e-5)
            close(evaluate.liquidus(ASSAY, CENTRAL, m), liquidus(ASSAY, m), atol=1.0e-6)

    def test_old_assessment(self):
        for i in range(3):
            a = 0.42
            g, h, d = assessment(i, a, 940.0)
            close(derivative(lambda x: assessment(i, x, 940.0)[0], a, 0.001), d)
            close(
                g - 940.0 * derivative(lambda t: assessment(i, a, t)[0], 940.0, 0.1), h
            )

    def test_nist(self):
        self.assertLess(abs(nist_na(1269.0)), 100)
        self.assertLess(np.exp(-nist_na(1007.0) / (R * 1007)), 0.49)

    def test_heavy(self):
        for j in (3, 4):
            for gate in (True, False):
                x = np.array([0.22, 0.55, 0.80])
                f = function(j, x, gate)
                g, d = f(900.0)
                close(g, prior(j, x, 900.0))
                close(
                    -(900.0**2) * derivative(lambda t: f(t)[1][0] / t, 900.0, 0.01),
                    d[1],
                    atol=2.0e-6,
                )
                close(derivative(lambda t: f(t)[1][1], 900.0, 0.01), d[2], atol=2.0e-6)
                close(
                    derivative(
                        lambda u: function(j, x + u, gate)(900.0)[1][0], 0.0, 0.001
                    ),
                    d[3],
                    atol=2.0e-5,
                )
                close(
                    derivative(
                        lambda u: function(j, x + u, gate)(900.0)[1][3], 0.0, 0.001
                    ),
                    d[4],
                    atol=0.005,
                )

    def test_transfer_feasibility(self):
        for j, t in ((3, 20.0), (4, 40.0)):
            limits = caloric(j, True, False)
            self.assertTrue(len(limits) == 1)
            self.assertFalse(constrain(phase_checks(j, True, t), limits))
            self.assertTrue(constrain(phase_checks(j, True, t + 5), limits))


class Constraints(unittest.TestCase):
    def test_analytic_envelope_against_lp(self):
        for t, x, y, b in data():
            for H in (None, LI_K.values(t)[1]):
                strips = system(x, y, b, H=H)
                windows = allowed(strips.constraints, (-1.0, 1.0))
                for a in (-0.77, -0.2, -0.05, 0.0, A, 0.35, 0.56, 0.92):
                    # Original enthalpy pair (H, B) in the physical units.
                    d = 2 * x - 1
                    q = 1 - a * d
                    mat = (4 * x * (1 - x) / q)[:, None] * np.column_stack(
                        [np.ones(len(x)), d / q]
                    )

                    def opt(direction):
                        return linprog(
                            direction,
                            A_ub=np.vstack([mat, -mat]),
                            b_ub=np.r_[y + b, -y + b],
                            bounds=[(H, H), (None, None)],
                        )

                    p = opt([0, 1])
                    self.assertEqual(
                        any(left <= a <= r for left, r in windows), p.success
                    )
                    if not p.success:
                        continue
                    close(p.fun, evalpoly(strips.low_B, a).max(), atol=1.0e-6)
                    close(
                        -opt([0, -1]).fun, evalpoly(strips.high_B, a).min(), atol=1.0e-6
                    )
                    close(opt([1, 0]).fun, evalpoly(strips.low_H, a).max(), atol=1.0e-6)
                    close(
                        -opt([-1, 0]).fun, evalpoly(strips.high_H, a).min(), atol=1.0e-6
                    )

    def test_minimum_width_and_witness(self):
        t, x, y, b = next(data())
        close(
            threshold(x, y, b, LI_K.values(t)[1], (-1.0, 1.0)),
            1.0656799154,
            atol=1.0e-8,
        )
        a, b, p, g = pair_witness()
        close([a, b], [0.3458, 0.0971])
        self.assertTrue(np.all(p > 0))
        self.assertGreater(p[0] / g, 0.49)

    def test_kernel_integrals(self):
        for t, s in [(1121.0, 1176.0), (1121.0, 1360.0)]:
            w, a, b, mid, tv, diff = kernels(t, s)

            def early(u):
                return (1 / u - 1 / s) / a

            def late(u):
                return (1 / t - 1 / u) / b

            close(early(mid), late(mid))
            close(quad(lambda u: early(u) - late(u), t, mid)[0], tv)
            close(quad(lambda u: u * (late(u) - early(u)), t, s)[0], diff)

            # A linear test heat C(t) = 5 + 0.01 t.
            def g(u):
                return (7 + 5 * u + 0.005 * u * u) / u - 5 * np.log(u) - 0.01 * u

            def h(u):
                return 7 + 5 * u + 0.005 * u * u

            i = g(t) - g(s)
            e = (i - w * h(t)) / a
            late_mean = (w * h(s) - i) / b
            close(
                [e, late_mean],
                [quad(lambda u: f(u) * (5 + 0.01 * u), t, s)[0] for f in (early, late)],
                atol=1.0e-9,
            )
            self.assertLess(abs(e - late_mean) / tv, 0.01 * (s - t))

    def test_oscillation(self):
        cases = pack()
        self.assertEqual(len(cases), 5)
        close(
            min(bounds(0.8, z[0], z[-1])[6] for idx, z in cases),
            41.503939645,
            atol=1.0e-6,
        )
        for i, z in cases:
            for end in z:
                x = 0.8
                d = 2 * x - 1
                for m, n in ((1.0, -1.0), (-1.0, 1.0), (0.0, -1.0)):
                    v = end.minimum(x, m, n)
                    sample = []
                    for lo, hi in end.segments:
                        a = np.linspace(lo, hi, 4001)
                        b = (
                            evalpoly(end.strips.low_B, a[:, None]).max(axis=1)
                            if n > 0
                            else evalpoly(end.strips.high_B, a[:, None]).min(axis=1)
                        )
                        y = (
                            4
                            * x
                            * (1 - x)
                            / (1 - a * d)
                            * (m * end.g + n * (end.h + d * b / (1 - a * d)))
                        )
                        sample.append(y.min())
                    self.assertLessEqual(v, min(sample) + 1.0e-6)
                    self.assertLess(min(sample) - v, 0.1)


class Results(unittest.TestCase):
    def test_regression(self):
        a = tail.reference_rows()
        self.assertEqual(set(a), {m.name for m in ALL})
        for m in (ANCHOR, FIXED):
            b = a[m.name]
            z = np.array([float(p["scaled"]) for k in tail.PRIMARY for p in b[k]])
            z = z[np.isfinite(z)]
            self.assertEqual(len(z), 27)
            self.assertEqual(sum(len(b[k]) for k in tail.PHASE), 26)
            if m == ANCHOR:
                close(tail.grades(z), [0.62533218, 1.72303111, 1.28993758, 3, 1, 0])
            else:
                close(tail.grades(z), [0.7797445, 2.03482392, 1.60627314, 6, 2, 1])

    def test_two_grid_calculations(self):
        kf = [r for r in rows("kf_contrast") if r["model"] == "anchored_field"]
        self.assertEqual(len(kf), 441)
        close(min(float(r["required_width1176"]) for r in kf), 468.436432)
        close(float(kf[220]["predicted_change"]), 87.717887)
        audit = rows("strict_enthalpy")
        self.assertEqual({r["model"] for r in audit}, {m.name for m in ALL})
        self.assertEqual(sum(int(r["scenarios"]) for r in audit), 13230)
        self.assertTrue(all(int(r["all1p5"]) == 0 for r in audit))
        q = rows("grid_balance")
        self.assertEqual(len(q), len(tail.CASES) * 441)
        nominal = {v["model"]: v for v in rows("balanced") if v["panel"] == "combined"}
        for v in q:
            if v["i"] == v["j"] == "10":
                for name in tail.FIELDS.split():
                    close(float(v[name]), float(nominal[v["model"]][name]), atol=1.0e-6)
        r = {v["model"]: v for v in rows("robust")}
        self.assertEqual(int(r["anchored_field"]["multiple1p5"]), 67)
        self.assertEqual(int(r["fixed"]["multiple1p5"]), 337)
        self.assertEqual(int(r["anchored_field"]["win_panel_phase"]), 323)
        self.assertEqual(int(r["anchored_field"]["win_phase"]), 441)
        self.assertEqual(int(r["anchored_field"]["multiple2"]), 0)

    def test_certified_bounds(self):
        self.assertGreater(float(rows("anchored_bound")[0]["margin"]), 0.05)
        self.assertGreater(float(rows("field_bound")[0]["Cp_floor"]), 56.5)
        for r in rows("certificate"):
            self.assertGreater(float(r["margin"]), 0.377)
        for r in rows("turns"):
            if r["model"] == "anchored_field":
                self.assertEqual(int(r["multiple"]), 0)
                self.assertEqual(int(r["min_H_turns"]), 1)
                self.assertEqual(int(r["max_H_turns"]), 1)

    def test_box_certificate_and_curve_scan(self):
        data = rows("scenario_shapes")
        self.assertEqual(len(data), 441)
        self.assertEqual({(r["i"], r["j"]) for r in data}, set(scenarios()[0]))
        self.assertTrue(all(int(r["Cp_other"]) == int(r["H_other"]) == 0 for r in data))
        self.assertTrue(all(int(r["liquidus_turns"]) == 1 for r in data))
        self.assertGreater(min(float(r["min_scaled_curvature"]) for r in data), 0.70)
        self.assertGreater(min(float(r["min_total"]) for r in data), 64)
        b = rows("box_limits")
        self.assertEqual(sum(int(r["cases"]) for r in b), 441)
        self.assertGreater(min(float(r["cp_floor"]) for r in b), 53.69)
        self.assertEqual([int(r["n"]) for r in rows("box_paths")], list(range(6, 14)))
        self.assertGreaterEqual(float(rows("box_margin")[0]["margin"]), 0.015)

    def test_vectorized_scenario_thermal_and_composition(self):
        ids, pars = scenarios()
        # Include the two extremes of h and the inherited central scenario.
        sel = [pars[1].argmin(), ids.index(("10", "10")), pars[1].argmax()]
        par = tuple(a[sel] for a in pars)
        x = edge(np.array([0.01, 0.15, 0.5, 0.95, 0.99]), LK)
        anchor = curves.reference_xx(X, par)
        for t in [732.9, ANCHOR_T, 1055.0, 1360.0]:
            h, c = curves.binary_heat(x, t, par)
            close(evaluate.value(x, t, par, ANCHOR)[0], h, atol=1e-8)
            close(
                c,
                derivative(lambda v: evaluate.value(x, v, par, ANCHOR)[0], t, 0.02),
                atol=1e-8,
            )
            cp, xx = curves.ternary(X, t, par, anchor)
            ref = state(X, t, ANCHOR)
            close(xx[1], ref.xx, atol=1e-7)
            close(cp[1], ref.cp, atol=1e-8)
            close(
                cp,
                derivative(lambda v: evaluate.value(X, v, par, ANCHOR)[0], t, 0.02),
                atol=1e-8,
            )
            for i in range(3):

                def mu(eps):
                    amt = X + eps * np.eye(3)[i]
                    y = amt / amt.sum(axis=1, keepdims=True)
                    return evaluate.value(y, t, par, ANCHOR)[1]

                close(xx[..., i], derivative(mu, 0.0, 1e-5), atol=1e-5)

    def test_peak_contrast(self):
        from peak_test import average
        from population import PURE_CP

        peaks = rows("peaks")
        self.assertEqual(len(peaks), 441)
        self.assertEqual(
            [sum(int(r[k]) for r in peaks) for k in ("passes", "early", "late")],
            [263, 55, 56],
        )
        c = average(np.array([820.0, 1140.0]), 40, scenarios()[1])
        for t, v in zip([820.0, 1140.0], c[220], strict=True):
            x = edge(0.5, LK)
            heat = (
                quad(lambda u: state(x, u, ANCHOR).cp, t - 20, t + 20)[0] / 40
                + x @ PURE_CP
            )
            close(heat, v, atol=1.0e-8)
        d = c[:, 1] - c[:, 0]
        lo = max(v for v, r in zip(d, peaks, strict=True) if int(r["early"]))
        hi = min(v for v, r in zip(d, peaks, strict=True) if int(r["late"]))
        self.assertLess(lo, -0.70)
        self.assertGreater(hi, 1.57)
        close((hi - lo) / 4, 0.56958255)
        self.assertTrue(
            all(abs(float(r["interval884_1083"]) - 77.1) < 5.8 for r in peaks)
        )

    def test_spline_crossings(self):
        # Check root approximation against the original functions.
        allrows = rows("transfer_markers")
        for j in [3, 4]:
            for gate in (False, True):
                salt = {3: "RbF", 4: "CsF"}[j]
                for mode in ("induction", "volume", "common"):
                    p = [
                        r
                        for r in allrows
                        if r["salt"] == salt
                        and int(r["field"]) == gate
                        and r["rule"] == mode
                    ]
                    self.assertEqual(len(p), 9 if j == 3 else 11)
                    for r in p:
                        x, t = float(r["xLi"]), float(r["predicted"])
                        v, w = function(j, x, gate)(t)
                        y = v + w * dict(rules())[mode][j]
                        self.assertLess(abs(max(drives(j, x, t, y[0], y[3]))), 0.01)


if __name__ == "__main__":
    unittest.main()
