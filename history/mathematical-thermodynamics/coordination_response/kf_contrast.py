"""Difference at the closest KF-rich markers, with each marker at its own x."""

import numpy as np
from probe import observations, scenarios
from phase import edge
from intervals import save
from evaluate import value
from environment import ANCHOR
from population import FIXED


def run():
    grid, pars = scenarios()
    observations_by_T = observations()
    output = []
    for model in (FIXED, ANCHOR):
        points = []
        for k in ("H1121", "H1176"):
            x, t, y, b = observations_by_T[k]
            i = np.argmin(x)
            predicted = value(edge(x[i], (0, 2)), t[i], pars, model)[0].ravel()
            points.append((x[i], y[i], b[i], predicted))
        x, y, b, p = points[0]
        xx, yy, bb, q = points[1]
        assert np.isfinite(b) and np.isnan(bb)
        change = yy - y
        for pair, d in zip(grid, q - p, strict=True):
            output.append(
                [model.name, *pair, x, xx, change, b, d, max(0.0, abs(change - d) - b)]
            )
    save(
        "kf_contrast",
        "model i j x1121 x1176 observed_change width1121 predicted_change required_width1176",
        output,
    )


if __name__ == "__main__":
    run()
