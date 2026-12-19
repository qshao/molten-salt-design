"""Feasibility intervals and transfer of the fluctuation variance budget."""

import numpy as np
from base28 import metrics, save
from caloric import MINT, MAXT, X, PURE, cp, baseline, dataset, THERMAL, SCALES
from induction import VOL, BORN, EPS, ht, Q, AMP, capacity, core, scale, make
from dataclasses import dataclass

T_OR = np.linspace(MINT, MAXT, 382)
SELECT = (("axis", "pim_bare"), ("rotor", "distance_Z"), ("triple", "pim_energy"))


def bounded(u, mode):
    if mode == "random":
        return np.ones_like(u)
    if mode == "H":
        return u
    if mode == "cos":
        return np.sqrt(2) * u / np.sqrt(1 + u * u)
    if mode == "overlap":
        return 2 * u / (1 + u * u)
    if mode == "angle":
        return np.arctan(u) / np.arctan(1.0)
    if mode == "spin":
        return np.tanh(u) / np.tanh(1.0)
    raise ValueError(mode)


def shape_stress():
    for j in (3, 4):
        for key, a in SELECT:
            m = ht.prior(j, 0.5, 1000.0)[1]
            fn = make(j, key, a).excess(np.array(0.5))
            for mode in ("H", "random", "cos", "overlap", "angle", "spin"):
                for ref in ("SP",) if j == 3 else ("SP", "D"):
                    for x, t, v, y, b in dataset(j):
                        p = 4 * x * (1 - x)
                        d = ht.prior(j, x, 1000)[1] / m - p
                        u = fn(t)[1] / m
                        pred = baseline(j, x, ref) + m * (
                            (u * p + d * bounded(u, mode)) @ v
                        )
                        yield j, key, a, mode, ref, x, y, b, pred, (pred - y) / b


@dataclass
class Response:
    source: np.ndarray
    where: np.ndarray
    p: np.ndarray
    d: np.ndarray
    y: np.ndarray
    w: np.ndarray

    def bounds(self):
        assert self.d.min() > 0
        lo = (self.y - self.w - self.p) / self.d
        hi = (self.y + self.w - self.p) / self.d
        a, b = lo.argmax(), hi.argmin()
        return [
            lo[a],
            hi[b],
            lo[a] <= hi[b],
            self.source[a],
            self.where[a],
            self.source[b],
            self.where[b],
        ]

    def score(self, n):
        z = (self.p + n * self.d - self.y) / self.w
        part = self.source != "OR"
        heat = metrics(z[part])
        cross = metrics(z[~part]) if not part.all() else None
        return (*heat[::4], *(cross[::4] if cross else ()))


def response(j, key, s=1.0, shape="H", ref="both"):
    source = []
    where = []
    data = []
    for x, t, v, y, w in dataset(j):
        d = capacity(j, x, shape, key) * (core(key, t / s)[1] @ v) * s
        for r in ("SP",) if j == 3 else (("SP", "D") if ref == "both" else (ref,)):
            source.append(r)
            where.append(x)
            data.append([baseline(j, x, r), d, y, w])
    if j == 3:
        d = capacity(j, X, shape, key) * core(key, T_OR / s)[2]
        p = cp(T_OR)
        source.extend(["OR"] * len(p))
        where.extend(T_OR)
        data.extend(np.stack((0 * p + PURE, d, p, 0.1 * p), axis=1))
    return Response(np.array(source), np.array(where), *np.array(data).T)


def ratios(j):
    for name in SCALES:
        yield name, scale(j, name)
    for name, q in [
        ("r", ht.RAD),
        ("Z", BORN),
        ("eps", EPS),
        ("screen", BORN / np.sqrt(EPS)),
        ("lo", BORN / EPS),
        ("site", ht.Z),
        ("stub", ht.W),
        ("volume", VOL),
        ("length", VOL ** (1 / 3)),
        ("total", ht.ALPHA + 7.9),
        ("spring", np.sqrt(1 / Q["spring"])),
        ("polar", np.sqrt(ht.ALPHA)),
    ]:
        yield name, q[j] / q[2]
    for source in ["pim", "crystal", "distance"]:
        for law in ["bare", "Z", "energy", "screen"]:
            k = source + "_" + law
            q = Q[k]
            v = (q[j] - q[0]) / (q[2] - q[0])
            yield k, v
            yield "sqrt_" + k, np.sqrt(v)


def main():
    save("saturation", "j law proxy mode pure xLi y width pred z", shape_stress())
    rows = []
    for key in THERMAL:
        for j in (3, 4):
            for sh in ["H", "random", "stub", "site", "volume"]:
                for ref in ("SP",) if j == 3 else ("SP", "D", "both"):
                    r = response(j, key, 1.0, sh, ref)
                    rows.append([key, j, sh, ref, *r.bounds()])
    tail = "low high feasible lower_source lower_x_or_T upper_source upper_x_or_T"
    save("intervals", "law j shape pure " + tail, rows)
    rows = []
    scores = []
    for key in THERMAL:
        for (name, s), (check, t) in zip(ratios(3), ratios(4), strict=True):
            assert name == check
            a = response(3, key, s)
            b = response(4, key, t)
            rows.extend(
                [[key, name, 3, s, *a.bounds()], [key, name, 4, t, *b.bounds()]]
            )
            for proxy, z in AMP.items():
                p = z[3] / s**2
                q = z[4] / t**2
                u = a.score(p)
                v = b.score(q)
                w = max((*u[1::2], v[1]))
                scores.append([key, name, proxy, s, t, p, q, *u, *v, w, w <= 1])
    save("budgets", "law energy j scale " + tail, rows)
    save(
        "budget_tests",
        "law energy proxy s_R s_C n_R n_C R_rms R_peak OR_rms OR_peak C_rms C_peak worst passed",
        scores,
    )


if __name__ == "__main__":
    main()
