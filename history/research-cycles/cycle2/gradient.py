"""Composition derivative required by a proposed congruent NaF + (K,Rb)F transition."""

from scipy.optimize import minimize_scalar
import numpy as np
from context41 import R, DATA, OUT, save
from surfaces import variants
from environments import catalog
from insertion import inputs


def stats(m, x, t, W):
    p, f, dry, face = inputs(x, t, W)
    mu = m("NKR", "F", x, t)
    parent = m("NR", "F", p, t)
    b = x[1] / (1 - x[1])

    def delta(v):
        return v[0] - v[-1]

    required = (delta(face) - delta(parent)) / b
    model = (delta(mu) - delta(parent)) / b

    def mean(u):
        q = np.array([u, 1 - u])
        z = np.array([u, b, 1 - u]) / (1 + b)
        return ((1 + b) * m.state("NKR", "F", z, t).g - m.state("NR", "F", q, t).g) / b

    d = 1.0e-4
    fd = (
        mean(p[0] - 2 * d) - mean(p[0] + 2 * d) + 8 * (mean(p[0] + d) - mean(p[0] - d))
    ) / (12 * d)
    assert abs(fd - model) < 1e-3
    result = dict(
        grad_required=required,
        grad_model=model,
        finite_check=abs(fd - model),
        delta_mu=delta(face - mu),
        sodium_gap=face[0] - mu[0],
        potassium_gap=face[1] - mu[1],
        rubidium_gap=face[2] - mu[2],
        dry_gap=dry - x @ mu,
    )
    for tag, ref in [("pure", -f), ("congruent", face)]:

        def obj(y):
            q = np.array([y, 1 - y])
            return (
                q
                @ (m("NR", "F", q, t) - ref[[0, 2]])
                / (R * t * (q @ np.log(q / x[[0, 2]])))
            )

        v = minimize_scalar(lambda y: -obj(y), bounds=(0.001, 0.999), method="bounded")
        y = round(v.x, 5)
        result[tag + "_cut"] = y
        result[tag + "_floor"] = obj(y)
    return result


def run():
    rows = []
    x = np.array(DATA[524].x)
    models = {
        k: v
        for k, v in variants().items()
        if not k.startswith("replace") or k[8:] in ("NR-F", "NK-F", "KR-F")
    }
    for tag, m in {**models, **catalog()}.items():
        for t in [884.15, 894.15, 904.15, 914.15]:
            for w in (2500, "collective"):
                rows.append(dict(model=tag, T=t, W=w, **stats(m, x, t, w)))
    save(OUT / "gradient.csv", rows)


if __name__ == "__main__":
    run()
