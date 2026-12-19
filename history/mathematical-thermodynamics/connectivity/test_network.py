import unittest
from itertools import product
import numpy as np
from numpy.testing import assert_allclose as close
from scipy.special import logsumexp

from network_groups import NETWORKS, solve, R, LI_K
from response import reduce_group, directions, cliques
from compare import records, score
from checks import square_groups
from loops import matrix, chain
from stress_loops import one
from asymmetry import observations, bounds, minimum
from liquid import Pair


class Tests(unittest.TestCase):
    def test_independent(self):
        for sizes in NETWORKS.values():
            t = 1031.0
            h = 130.0
            g, e, c, m, _, corr = solve(sizes, t, h, 0.0)
            close([g, e, c], Pair(0.0, h=h).values(t), atol=1e-9)
            close(corr, m * m)

    def test_clique(self):
        for n in (3, 5, 9):
            t = 1060.0
            h, j = 65.0, 1200.0
            m = np.array([sum(s) for s in product([-1, 1], repeat=n)])
            q = h * m + j * (m * m - n) / (2 * (n - 1))
            z = logsumexp(q / t)
            p = np.exp(q / t - z)
            close(
                solve((n,), t, h, j)[:3],
                [
                    -R * t * (z - n * np.log(2)) / n,
                    -R * p @ q / n,
                    R * p @ (q - p @ q) ** 2 / (n * t * t),
                ],
            )

    def test_derivatives(self):
        for s in NETWORKS.values():
            for t in [795.0, 1020.0, 1250.0]:
                g, h, c, *_ = solve(s, t, 31.0, 1291.0)
                dt = 0.005
                a = solve(s, t + dt, 31.0, 1291.0)
                b = solve(s, t - dt, 31.0, 1291.0)
                close(h, g - t * (a[0] - b[0]) / (2 * dt), rtol=2e-7, atol=1e-5)
                close(c, (a[1] - b[1]) / (2 * dt), atol=1e-6)
                self.assertGreater(c, 0)

    def test_reproduce(self):
        for tag, name, targets in (
            ("mean", "mean", [7.753691, 75.834287, 3.348371, 3.966757, 8.807712]),
            ("graph8", "edges", [8.850567, 76.900836, 3.348371, 4.576552, 10.208235]),
        ):
            ids, p = records(tag)
            central = tuple(v[[ids.index((10, 10))]] for v in p)
            close(score(name, central)[0, 1:6], targets, atol=1e-6)

    def test_matrix(self):
        # Compare periodic transfer trace with all sign configurations of two 3x3 cells.
        s = 3
        h, j = 58.0, 1098.0
        t = 1050.0
        states = 1 - 2 * ((np.arange(2**18)[:, None] >> np.arange(18)) & 1)
        cells = states.reshape(-1, 2, s, s)
        for width in [1, 2]:
            q, d, dd = matrix(s, width, t, h, j)
            for a in [q, d, dd]:
                close(a, a.T, atol=1e-9)
            rows = cells.sum(axis=3)
            cols = cells.sum(axis=2)
            for k in range(width):
                cols[:, :, k] += cells[:, ::-1, k, k] - cells[:, :, k, k]
            pairs = ((rows**2 + cols**2 - 2 * s) // 2).sum(axis=(1, 2))
            energy = h * states.sum(axis=1) + j * pairs / 4
            close(np.trace(q @ q), np.exp(energy / t).mean(), rtol=1e-11)

    def test_chain(self):
        p = LI_K.u, LI_K.h, LI_K.j
        for t in (804.0, 1030.0, 1260.0):
            g, h, c = chain(5, 1, t, p)
            close(one(t, p), [g, h], atol=1e-8)
            dt = 0.005
            a = chain(5, 1, t + dt, p)
            b = chain(5, 1, t - dt, p)
            close(h, g - t * (a[0] - b[0]) / (2 * dt), atol=1e-5)
            close(c, (a[1] - b[1]) / (2 * dt), atol=1e-6)
        self.assertEqual(sum(square_groups(5)[2]), 2**25)

    def test_response(self):
        rng = np.random.default_rng(823)
        for n in (3, 4):
            e = directions(n)
            f = rng.normal(size=3)
            chi = rng.normal(size=n)
            a, b, c = 0.9, 2.0, 0.4
            source = -0.4
            constant, h, k = reduce_group(a, b, c, e, source, f, chi)
            close(k, (np.ones((n, n)) - np.eye(n)) * (a - b / (n - 1) - c / n), atol=1e-13)
            for signs in product([-1, 1], repeat=n):
                v = np.array(signs)
                z = source + np.sqrt(a) * sum(v)
                mu = f + np.sqrt(b) * e.T @ v
                q = chi + np.sqrt(c) * v
                q -= q.mean()
                close(q.sum(), 0.0, atol=1e-14)
                close(constant - h @ v - v @ k @ v / 2, -(z * z + mu @ mu + q @ q) / 2, atol=1e-12)
            for j in [-460.0, 1100.0]:
                t = 1000.0
                ent, cp, *_ = cliques(n, 4, t, 58.0, j)
                close(
                    cp,
                    (cliques(n, 4, t + 0.01, 58.0, j)[0] - cliques(n, 4, t - 0.01, 58.0, j)[0])
                    / 0.02,
                    atol=1e-7,
                )
                if j > 0:
                    close([ent, cp], solve((n,) * 4, t, 58.0, j)[1:3])

    def test_intervals(self):
        from scipy.optimize import linprog

        obs = list(observations().values())
        for scale in (1.0, 1.25, 1.4, 1.5):
            rows = []
            rhs = []
            for k, group in enumerate(obs):
                for x, y, b in group:
                    for sign in (-1, 1):
                        target = y + sign * b * scale
                        row = np.zeros(4)
                        row[0] = (2 * x - 1) * target
                        row[k + 1] = 4 * x * (1 - x)
                        rows.append(sign * row)
                        rhs.append(sign * target)
            ans = linprog([0] * 4, A_ub=rows, b_ub=rhs, bounds=[(-1, 1)] + [(None, None)] * 3)
            lo, hi = bounds(obs, scale)
            self.assertEqual(ans.success, lo <= hi)
        close(minimum(obs), 1.3959210431)


if __name__ == "__main__":
    unittest.main()
