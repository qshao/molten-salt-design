"""Reference cancellation and a bound for a continuum of admissible network nodes."""

import numpy as np
from scipy.special import xlogy
from base29 import save, R
from separation import FAMILY, REFS, scenario, solidcases
from nodes29 import NETS
from plane28 import X, N
from phase_reference import fusion


def test(t, z, x=X):
    y = (1 - z[:, None]) * x + z[:, None] * N
    v = np.vstack([x, y])

    def inc(w):
        return (w[..., 1:] - (1 - z) * w[..., :1]) / z

    de, _ = scenario(v, t)
    ds = inc(de.T).max(0)
    names = list(FAMILY) + list(REFS)
    W = np.array(
        [q.crust("LNKC").model.build(v).bulk(t)[0] for q in (FAMILY | REFS).values()]
    )
    I = inc(W)
    I[: len(FAMILY)] += ds
    base = I[names.index("off")]
    bound = base.copy()
    loose = base.copy()
    for i, j, k, E, F in NETS["conserve_strain"].crust("LNKC").model.cells():
        if 1 in (i, j, k):
            u = 6 * np.prod(y[:, [i, j, k]], axis=-1) / z
            loose += u * F
            bound += u * (F + (E - F) * (1 - y[:, k]) ** 4)
        else:
            u = 6 * np.prod(x[[i, j, k]]) * (1 - z) * (2 - z) * (-E)
            loose += u
            bound += u
    assert (
        I[
            [
                names.index(n)
                for n in [
                    "trace",
                    "fixed_strain",
                    "free",
                    "free_strain",
                    "conserve",
                    "conserve_strain",
                ]
            ]
        ]
        <= bound + 1e-5
    ).all()
    return I.max(0), np.array(names)[I.argmax(0)], base, loose, bound


def run():
    rows = []
    uncertainty = []
    variation = []
    for t in [651.75, 658.4, 659.15, 661.55, 663.3]:
        # Envelope allows perturbations that vary from case to case.
        sd = solidcases(t)
        A = max(e[3][1] for e in sd)
        penalty = max(e[3][2] - fusion(2, t, e[0])[0] for e in sd)
        for t3 in [661.2, 663.2, 666.2, 671.2]:
            H = np.array([12000.0, 18000.0, 25000.0, 40000.0, 60000.0])
            delta = penalty * X[2] + H * max(0.0, 1 - t / t3)
            z = -np.expm1(-delta / (R * t))
            req = -R * t * np.log(z) - A
            inc, name, base, free, bound = test(t, z)
            for j, h in enumerate(H):
                rows.append(
                    [
                        t,
                        t3,
                        h,
                        A,
                        penalty,
                        delta[j],
                        z[j],
                        req[j],
                        name[j],
                        inc[j],
                        base[j],
                        free[j],
                        bound[j],
                        req[j] - max(inc[j], bound[j]),
                    ]
                )
        # At fixed z, infer limiting temperature and effective H, no derivative fit.
        z = np.arange(0.005, 0.121, 0.005)
        inc, who, _, loose, bound = test(t, z)
        for k, J in [
            ("finite", inc),
            ("monotone", loose),
            ("prior", bound),
            ("union", np.maximum(inc, bound)),
        ]:
            cap = (
                -(R * t * (xlogy(z, z) + xlogy(1 - z, 1 - z)) + z * (A + J)) / (1 - z)
                - X[2] * penalty
            )
            j = cap.argmax()
            B = cap[j]
            uncertainty.append(
                [
                    t,
                    k,
                    z[j],
                    J[j],
                    B,
                    t / (1 - B / 25000),
                    t / (1 - B / 40000),
                    B / (1 - t / 661.2) if t < 661.2 else "",
                ]
            )
    for scale in (0.0, 0.01, 0.02, 0.03):
        for i, j in sorted(
            set(
                [
                    (scale, 0),
                    (-scale, 0),
                    (0, scale),
                    (0, -scale),
                    (scale, -scale),
                    (-scale, scale),
                ]
            )
        ):
            u = X + np.array([i, 0, j, -i - j])
            t = 659.15
            z = np.array([0.025, 0.035, 0.045])
            inc, who, base, free, bnd = test(t, z, u)
            sd = solidcases(t)
            A = max(e[3][1] for e in sd)
            penalty = max(e[3][2] - fusion(2, t, e[0])[0] for e in sd)
            for h in [25000.0, 40000.0]:
                cap = u[2] * penalty + h * (1 - t / 661.2)
                gaps = (
                    z * (A + np.maximum(inc, bnd))
                    + R * t * (xlogy(z, z) + xlogy(1 - z, 1 - z))
                    + (1 - z) * cap
                )
                v = gaps.argmin()
                variation.append([scale, u[0], u[2], u[3], h, z[v], gaps[v]])
    save(
        "insertion",
        "T T3 Hmax A penalty delta z required limiting finite base monotone prior margin",
        rows,
    )
    save("budgets", "T panel z insertion delta T3_25 T3_40 H_at_661", uncertainty)
    save("face", "scale Li K Cs Hmax z upper", variation)


if __name__ == "__main__":
    run()
