"""Independent checks of the local statistical calculation."""

from bridge_model import Exchange, response, contrasts
from base_model import c, V12, KEYS, OUT, R
import numpy as np


def verify():
    rows = []
    rng = np.random.default_rng(802)
    for s, a in KEYS:
        for thermal in [False, True]:
            for center in [False, True]:
                x = rng.dirichlet(np.ones(4))
                t = rng.uniform(715.0, 1170.0)
                D, E = contrasts(s, a)
                d = E / (R * t) if thermal else D.copy()
                if center:
                    d = d - d.mean()
                for law in ["eq", "both", "mean"]:
                    w = np.r_[d, 0]
                    p = x.copy()
                    if law == "both":
                        w = np.r_[w, -w]
                        p = np.r_[p, p] / 2
                    v = p * np.exp(-w)
                    v /= v.sum()
                    avg = v @ w
                    g = v @ np.log(v / p) + avg
                    var = v @ (w - avg) ** 2
                    if law == "mean":
                        g = avg = p @ w
                        var = 0
                    f, _, _, h, cp = response(x[:3], d, law)
                    err = max(abs(g - f), abs(avg - h), abs(cp - var))
                    assert err < 1e-11
                    y = x[:3] / x[:3].sum()
                    model = Exchange(law, center, thermal)
                    z = model.state(s, a, y, t) - V12.state(s, a, y, t)
                    if thermal:
                        assert z.cp > -1e-11
                    else:
                        assert z.enthalpy == z.cp == 0
                    rows.append(dict(s=s, a=a, law=model.name, check=err, Cp=z.cp))
    c.save(OUT / "bridge" / "identity.csv", rows)
    print(len(rows), max(r["check"] for r in rows))


if __name__ == "__main__":
    verify()
