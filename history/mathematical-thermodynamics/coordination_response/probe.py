"""Local constraints on a Gibbs shape and its thermal derivative."""

import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "framework"))
from sharing import observations, LI_K, A, R as R, fraction as fraction, scenarios as scenarios  # noqa: E402
from references import FLINAK as FLINAK, LI_NA as LI_NA, NA_K as NA_K  # noqa: E402


def data():
    for label, (x, t, y, b) in observations().items():
        if label.startswith("H"):
            v = np.isfinite(b)
            yield int(t[0]), x[v], y[v], b[v]


def limits(x, y, b, a, scale=1.0):
    """Feasible H and B intervals as projections of linear strips at each a."""
    d = 2 * x - 1
    den = 1 - np.asarray(a)[..., None] * d
    ratio = den * den / (4 * x * (1 - x))
    low = (y - scale * b) * ratio
    high = (y + scale * b) * ratio
    # l_i <= H + C*d_i <= u_i ; C=B-a*H
    i, j = np.triu_indices(len(d), 1)
    neg = d[i] > d[j]
    i, j = np.where(neg, j, i), np.where(neg, i, j)
    span = d[j] - d[i]

    def projection(q):
        alpha = (q - d[i]) / span
        beta = 1 - alpha
        lo = (
            np.maximum(beta, 0) * low[..., i]
            + np.minimum(beta, 0) * high[..., i]
            + np.maximum(alpha, 0) * low[..., j]
            + np.minimum(alpha, 0) * high[..., j]
        )
        hi = (
            np.maximum(beta, 0) * high[..., i]
            + np.minimum(beta, 0) * low[..., i]
            + np.maximum(alpha, 0) * high[..., j]
            + np.minimum(alpha, 0) * low[..., j]
        )
        return lo.max(axis=-1), hi.min(axis=-1)

    bottom, h = projection(0)
    delta = ((low[..., j] - high[..., i]) / span).max(axis=-1) - (
        (high[..., j] - low[..., i]) / span
    ).min(axis=-1)
    aa = np.asarray(a)[..., None]
    k = (aa * d[j] - 1) / span
    w = (1 - aa * d[i]) / span
    return (
        bottom,
        h,
        (k * high[..., i] + w * low[..., j]).max(axis=-1),
        (k * low[..., i] + w * high[..., j]).min(axis=-1),
        delta,
    )


def fixed(x, y, b, a, H, scale=1.0):
    d = 2 * x - 1
    v = 1 - np.asarray(a)[..., None] * d
    c = v * (v * y / (4 * x * (1 - x)) - np.asarray(H)[..., None]) / d
    err = scale * b * v * v / (4 * x * (1 - x) * abs(d))
    return (c - err).max(axis=-1), (c + err).min(axis=-1)


if __name__ == "__main__":
    for t, x, y, b in data():
        G, H, C = LI_K.values(t)
        for domain in ((-0.999, 0.999), (0.0, 0.22), (0.05, 0.16), (A, A)):
            a = np.linspace(*domain, 20001 if domain[0] != domain[1] else 1)
            bottom, h, p, q, v = limits(x, y, b, a)
            r, s = fixed(x, y, b, a, H)
            good = v <= 0
            ff = r <= s
            print(
                t,
                domain,
                "fixed H range",
                (a[ff].min(), a[ff].max()) if ff.any() else "empty",
                "free H",
            )
            if good.any():
                print(
                    *(
                        round(k, 5)
                        for k in [
                            a[good].min(),
                            a[good].max(),
                            bottom[good].min(),
                            h[good].max(),
                            p[good].min() / (-G),
                            q[good].max() / (-G),
                        ]
                    )
                )
