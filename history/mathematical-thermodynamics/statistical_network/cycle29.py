"""Cross-temperature cancellation against a feasible solid assemblage at X."""

import numpy as np
from dataclasses import replace
from base29 import R, save
from separation import FAMILY, REFS, MAIN, scenario, solidcases
from plane28 import X, N
from phase_reference import fusion
from scipy.special import xlogy


def pure_plane(q, t):
    # pure Li, pure K and LC at the same composition as the ternary liquid
    return (
        (X[0] - X[3]) * fusion(0, t, q.ref)[0]
        + X[2] * fusion(2, t, q.ref)[0]
        + 2 * X[3] * q.standard(t)[2, 0]
    )


def main():
    z = np.arange(0.005, 0.131, 0.005)
    y = (1 - z[:, None]) * X + z[:, None] * N
    v = np.vstack([X, y])
    models = FAMILY | REFS
    names = list(models)
    w = [q.crust("LNKC").model.build(v) for q in models.values()]

    def energy(t):
        return np.stack([b.bulk(t)[0] for b in w]) + R * t * xlogy(v, v).sum(1)

    def energy0(t):
        d, _ = scenario(v, t)
        return energy(t), d.T

    rows = []
    detail = []
    upper = {s: energy0(s) for s in [661.2, 663.2, 666.2, 671.2]}
    for t in [651.75, 658.4, 659.15, 661.55, 663.3]:
        g, grid = energy0(t)
        states = solidcases(t)
        for h, (p, pg) in upper.items():
            if h < t:
                continue
            scale = (1 - z) * t / h
            d = g[:, 1:] - p[:, 0, None] * scale
            de = grid[:, 1:] - pg[:, 0, None] * scale
            d[:68] += de.max(0)
            sides = []
            for ref, mid, ss, offs, *_ in states:
                if ss == "absent":
                    continue
                c = replace(MAIN, middle=mid, reference=ref).crust("LNKC")
                s = y @ offs - scale * pure_plane(c, h)
                sides.append(s)
                vmax = d.max(0) + s
                i = vmax.argmin()
                detail.append(
                    [t, h, ref, mid, ss, z[i], vmax[i], names[d[:, i].argmax()]]
                )
            scores = d.max(0) + np.max(sides, axis=0)
            i = scores.argmin()
            j = d[:, i].argmax()
            ss = [a[:3] for a in states if a[2] != "absent"][
                np.argmax(np.array(sides)[:, i])
            ]
            rows.append(
                [
                    t,
                    h,
                    z[i],
                    scores[i],
                    names[j],
                    *ss,
                    -scores[i] / scale[i],
                    -scores[i] / z[i],
                ]
            )
    save("cycle", "T T3 z upper limiting ref middle solids face_slack per_Na", rows)
    save("cycle_detail", "T T3 ref middle solids z upper limiting", detail)


if __name__ == "__main__":
    main()
