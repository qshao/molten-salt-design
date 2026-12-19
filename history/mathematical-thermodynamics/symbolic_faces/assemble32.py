# ruff: noqa: E402
"""Homogeneous continuation of ternary excess terms into one Gibbs surface."""

import sys as runtime
from dataclasses import dataclass, replace
import numpy as np
from search32 import HERE, read, save

runtime.path.insert(1, str(HERE.parent / "melting_events"))
from models31 import (
    Model,
    ALL,
    change,
    full,
    Response,
    Context,
    feed,
    FEED,
    pressure,
    highest,
    R,
)
from stability30 import mesh
from audit30 import vector, shifts, standards
from phase31 import trace, EXACT, analyze
from unittest.mock import patch


def extend(nodes, x, t):
    bulk = np.zeros(3)
    grad = np.zeros(4)
    for face, name in nodes:
        ix = ["LNKC".index(k) for k in face]
        if name == "trace" or min(x[ix]) <= 0:
            continue
        s = x[ix].sum()
        u = np.zeros(4)
        u[ix] = x[ix] / s
        b, mu = change(ALL[name], u, t)
        bulk += s**3 * b
        grad[ix] += s**2 * (mu[ix] + 2 * b[0])
    return bulk, bulk[0] + grad - x @ grad


class Block(Response):
    def point(self, x, t):
        return extend(self.case.nodes, full(x, self.sys), float(t))


class Solver(Context):
    def build(self, x, second=False):
        q = super().build(x, second)
        if isinstance(q, Response):
            return Block(self, q.b, np.asarray(x))
        return q


@dataclass(frozen=True)
class Network(Model):
    nodes: tuple = ()

    def crust(self, sys, method="kohler"):
        c = super().crust(sys, method)
        return replace(c, model=Solver(c.model.m, self))


def model(cut):
    nodes = tuple(
        (v["system"], v["law"])
        for v in read(HERE / "results/selected.csv")
        if v["cut"] == cut
    )
    assert len(nodes) == 3
    return Network(cut, key="faces", nodes=nodes)


def validate(m):
    for x in [FEED, np.array([0.3, 0.2, 0.25, 0.25])]:
        b, u = extend(m.nodes, x, 700.0)

        def energy(z):
            return z.sum() * extend(m.nodes, z / z.sum(), 700.0)[0][0]

        np.testing.assert_allclose(x @ u, b[0], atol=1e-8)
        step = 0.000002
        for k in np.eye(4):
            np.testing.assert_allclose(
                (energy(x + step * k) - energy(x - step * k)) / (2 * step),
                k @ u,
                atol=0.001,
            )
        hi, lo = [extend(m.nodes, x, t)[0] for t in [700.05, 699.95]]
        np.testing.assert_allclose(b[0] - 700 * (hi[0] - lo[0]) / 0.1, b[1], atol=0.001)
        np.testing.assert_allclose((hi[1] - lo[1]) / 0.1, b[2], atol=1.0e-5)
    for face, name in m.nodes:
        x = full([0.35, 0.4, 0.25], face)
        b, d = extend(m.nodes, x, 700.0)
        v, w = change(ALL[name], x, 700.0)
        np.testing.assert_allclose(b, v, atol=1e-8)
        np.testing.assert_allclose(d[x > 0], w[x > 0], atol=1e-8)


def evaluate():
    summary = []
    margins = []
    shapes = []
    for cut in ["S5", "printed"]:
        m = model(cut)
        validate(m)
        c = m.crust("LNKC")
        p = pressure(c.model.build(FEED).partials(900.0)[0, -1])
        hot = float(highest(c.prepare(feed(0.1)), lo=550.0)[0])
        with patch("phase31.change", lambda model, x, t: extend(model.nodes, x, t)):
            low, high, jump, heat, out = trace(m, EXACT, [651.75, 725.15])
        assert abs(hot - 729.5) < 3 and 0.502 < p < 0.538
        curv = []
        cp = []
        for sys, u in mesh():
            x = full(u, sys)
            crust = m.crust(sys)
            for t in [659.15, 732.5, 900.0, 1150.0]:

                def mu(y):
                    return (
                        replace(m, fast=True).crust(sys).model.build(y).partials(t)[0]
                    )

                D = np.eye(len(u))[:-1] - np.eye(len(u))[-1]
                h = 1.0e-5
                J = (
                    np.array([(mu(u + h * v) - mu(u - h * v)) / (2 * h) for v in D])
                    @ D.T
                )
                W = np.linalg.inv(np.linalg.cholesky(R * t * (D / u) @ D.T))
                H = W @ J @ W.T
                assert np.max(abs(H - H.T)) < 1.0e-5
                curv.append(1 + np.linalg.eigvalsh(0.5 * (H + H.T)).min())
                cp.append(
                    u @ crust.model.cp(crust.ref) + crust.model.build(u).bulk(t)[2]
                )
                shapes.append([cut, sys, *x, t, curv[-1], cp[-1]])
        summary.append(
            [
                cut,
                p,
                hot,
                low,
                high,
                out[651.75][2],
                out[725.15][2],
                analyze(EXACT)[3] / out[725.15][2],
                len(curv),
                min(curv),
                sum(v <= 0 for v in curv),
                min(cp),
            ]
        )
        for t, h in [(651.75, 671.2), (659.15, 661.2)]:
            a = vector(c.model, t, h, 732.5)
            s = standards(t, h, 732.5)
            d = shifts(t, h, 732.5)
            w = np.array([0.626, 0, 0.065, 0.309, 0, 0, 0])
            margins.append([cut, t, h, a @ w + (s @ w).max() + (d @ w).max()])
    save(
        "network",
        "cut pressure hot10 onset hotINL mass651 mass725 Cs725 n min_curvature unstable min_Cp",
        summary,
    )
    save("curves", "cut sys L N K C T curvature Cp", shapes)
    save("margins", "cut low high upper", margins)


if __name__ == "__main__":
    evaluate()
