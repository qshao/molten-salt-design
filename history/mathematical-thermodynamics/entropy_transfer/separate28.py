"""One necessary inequality for *all* fixed-weight convex combinations.

No search for weights. The separator is a retrospective test, not a term
in any model. Paired scenarios affect all models through a common shift.
"""

import numpy as np
from base28 import R, save
from plane28 import X, N, plane, standard, cost
from vapor28 import T, U, P, W, infer, feed, pure
from pathscores import batch, MAIN, N as COUNT, CENTER
from quantum28 import tests
from vapor_limit import cases
from dataclasses import replace

Z = 0.06
Y = X + Z * (N - X)
LAMBDA = 0.1


def at(q, t):
    c = q.crust("LNKC")
    a, s, u, v = plane(c, t)
    assert u.min() > 0 and v < 0
    intercept = Y @ (standard(c, t) - a) + R * t * np.sum(Y * np.log(Y))
    m = batch(q, "LNKC").model
    d = intercept + m.build(np.tile(Y, (COUNT, 1))).bulk(np.full(COUNT, t))[0]
    mu = m.build(np.tile(feed(U), (COUNT, 1))).partials(np.full(COUNT, T))[0, :, -1]
    np.testing.assert_allclose(d[CENTER], cost(c, t, np.array([Z]))[4][0], atol=1.0e-6)
    return d, mu


def main(extend=False):
    lam = 0.08 if extend else LAMBDA
    panel = dict(tests())
    if extend:
        panel.update(
            {
                r: replace(MAIN, response=r)
                for r in cases()
                if r not in ("off", MAIN.response)
            }
        )
    suffix = "_expanded" if extend else ""
    lines = []
    diag = []
    for t in (620.0, 625.0, 630.0, 635.0, 640.0, 645.0, 651.75, 659.15, 661.55):
        arr = np.stack([at(q, t) for name, q in panel.items()])
        D, M = arr[:, 0, :], arr[:, 1, :]
        dif = arr - arr[:, :, :1]
        np.testing.assert_allclose(dif - dif[0], 0.0, atol=1.0e-6)
        for pr, n in [("piecewise", 2), ("piecewise", 0), ("first", 2), ("thesis", 0)]:
            threshold = infer(P + W, pr, n)[2]
            up = D - lam * (M - threshold)
            imax = np.unravel_index(up.argmax(), up.shape)
            a, b = pure(T, pr)
            must = threshold - up.max() / lam
            activity = U * np.exp(must / (R * T))
            pressure = a * activity + n * b * activity**2
            labels = [key for key, value in panel.items()]
            diag.append(
                [
                    t,
                    pr,
                    n,
                    threshold,
                    up[:, CENTER].max(),
                    up.max(),
                    labels[imax[0]],
                    imax[1],
                    must,
                    pressure,
                ]
            )
            if (pr, n) == ("piecewise", 2):
                for i, key in enumerate(labels):
                    lines.append(
                        [
                            key,
                            t,
                            D[i, CENTER],
                            M[i, CENTER],
                            D[i].min(),
                            D[i].max(),
                            M[i].min(),
                            M[i].max(),
                            up[i, CENTER],
                            up[i].max(),
                        ]
                    )
            if t >= 651.75:
                assert up.max() < 0.0
    save(
        "inequality" + suffix,
        "T gas n mu_upper center bound model index mu_necessary P_necessary",
        diag,
    )
    save(
        "witness" + suffix,
        "model T d mu d_low d_high mu_low mu_high penalty upper",
        lines,
    )


if __name__ == "__main__":
    main()
    main(True)
