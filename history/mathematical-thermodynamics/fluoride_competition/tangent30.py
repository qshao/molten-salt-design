"""Necessary tangent half-spaces for homogeneous upper liquids."""

from dataclasses import replace
import numpy as np
from base30 import X, R, feed, BG, MAIN, save
from gates30 import HI, LO, TEST, laws, label, correction, scenario, solidcases
from witness30 import trials, evaluate, separate
from separation import FAMILY, REFS
from pathscores import batch, CENTER
from plane28 import standard


def directions(x):
    return np.vstack([np.eye(4)[x > 0], np.array([0.5, 0, 0, 0.5])])


def upper(x, h, names):
    # Cancellation of affine liquid gauge via the corresponding solid standards.
    a = directions(x)
    log = R * h * np.log(np.where(x > 0, x, 1))

    def part(c):
        return -(c.model.build(x).partials(h)[0] + log) @ a.T

    init = {bg: part(c) for bg, c in BG.items()}
    values = []
    for law in laws():
        for proj in ("kohler", "muggianu"):
            if law is None and proj != "kohler":
                continue
            q = correction(law, x, h, proj)[1]
            for bg in BG:
                assert (label(law), proj, bg) == names[len(values)]
                values.append(init[bg] - q @ a.T)
    for item in (FAMILY | REFS).values():
        values.append(part(item.crust("LNKC")))
    c = batch(MAIN, "LNKC")
    p = c.model.build(np.tile(x, (441, 1))).partials(np.full(441, h))[0]
    d = -(p - p[CENTER]) @ a.T

    def side(crust):
        return -np.r_[standard(crust, h)[x > 0], crust.standard(h)[2, 0]]

    return np.array(values), d, side


def checks(t, high, r, w):
    x = trials()
    names, values = evaluate(t, high, x)
    g, eps = scenario(x, t)
    details = solidcases(t)
    hot = upper(feed(0.10), 732.5, names)
    for h in high:
        cold = upper(X, h, names)
        for test in ["face", "both", "hot"]:
            block = {"face": [cold], "both": [cold, hot], "hot": [hot]}[test]
            if test == "hot" and h != high[0]:
                continue
            a = np.column_stack(
                [
                    values[:, : len(x)],
                    *[b[0] for b in block],
                    -values[:, -1],
                    values[:, -1],
                ]
            )
            d = np.column_stack([g.T, *[b[1] for b in block], -eps, eps])
            labels = (
                [str(i) for i in range(len(x))]
                + ([] if test == "hot" else "X_L X_K X_C X_LC".split())
                + ([] if test == "face" else "hot_L hot_N hot_K hot_C hot_LC".split())
                + ["mu_hi", "mu_lo"]
            )
            s = []
            for ref, mid, ss, off, *_ in details:
                if ss == "absent":
                    continue
                c = replace(MAIN, reference=ref, middle=mid).crust("LNKC")
                s.append(np.r_[x @ off, *[b[2](c) for b in block], HI, -LO])
            s = np.array(s)
            assert len(s) == 33 and a.shape[1] == len(labels)
            for group, idx in {
                "balanced": [
                    i
                    for i, (k, p, b) in enumerate(names)
                    if b != "prior" and "free" not in k
                ],
                "union": list(range(len(names))),
            }.items():
                for gas in [0, 1]:
                    end = len(labels) - (0 if gas else 2)
                    b = a[idx]
                    m = np.zeros(len(labels))
                    m[:end] = separate(b[:, :end], s[:, :end], d[:, :end])
                    u = b @ m
                    k = (s @ m).argmax()
                    v = u.max() + (s @ m).max() + (d @ m).max()
                    key = [t, h if test != "hot" else "", test, group, gas]
                    r.append(
                        [
                            *key,
                            len(idx),
                            v,
                            *names[idx[u.argmax()]],
                            *(tuple(z[:3] for z in details if z[2] != "absent")[k]),
                        ]
                    )
                    for i in np.flatnonzero(m):
                        w.append(
                            [*key, labels[i], m[i], *(x[i] if i < len(x) else [""] * 4)]
                        )


def main():
    r, w = [], []
    for t, h in [(TEST, [661.2, 666.2, 671.2, 681.2]), (651.75, [661.2, 666.2])]:
        checks(t, h, r, w)
    save(
        "tangent",
        "T high test group gas laws upper law projection bg ref middle solid",
        r,
    )
    save("tangent_weights", "T high test group gas condition weight L N K C", w)


if __name__ == "__main__":
    main()
