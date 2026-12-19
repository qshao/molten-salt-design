"""Global binary curvature over 450 to 1500 K via inverse-temperature tangents."""

from moments import coef, raw, OUT, ROOT, R, np, save, read, KEYS
from common import ORDER, combinations
from numpy.polynomial import Polynomial as P


def lower():
    rows = []
    x = P([0, 1])
    q = x * (1 - x)
    for a in ["F", "Cl"]:
        for s in map("".join, combinations(ORDER, 2)):
            for k in ["M2", "M3", "A2", "A3", "S2", "S3"]:
                if k.startswith("S") and (s, a) not in KEYS:
                    continue
                bounds = []
                for t, u in zip(
                    [450, 600, 800, 1000, 1250], [600, 800, 1000, 1250, 1500]
                ):
                    G, H, c = coef(s, a, t, k)
                    assert c[0] >= -1e-10 and max(abs(c[1:])) < 1e-9
                    for v in [t, u]:
                        p = 1 + q * (q * P(G / t + H * (1 / v - 1 / t))).deriv(2) / R
                        pts = [0.0, 1.0] + [
                            z.real
                            for z in p.deriv().roots()
                            if abs(z.imag) < 1e-9 and 0 < z.real < 1
                        ]
                        bounds.extend((p(z), t, v, z) for z in pts)
                m, t, v, z = min(bounds)
                rows.append(
                    dict(
                        pair=s + "-" + a,
                        kind=k,
                        gamma_lower=m,
                        tangent_T=t,
                        evaluation_T=v,
                        x=z,
                    )
                )
    save(OUT / "intervals.csv", rows)


def windows():
    obs = sorted(
        [
            r
            for r in read(ROOT / "cycle3/results/chloride_caloric.csv")
            if r["quantity"] == "activity" and r["model"] == "38"
        ],
        key=lambda r: -float(r["x_Rb"]),
    )
    rows = []
    for i, (a, b) in enumerate(zip(obs, obs[1:])):
        x, y = [1 - float(r["x_Rb"]) for r in [a, b]]
        v = np.log(float(b["obs"]) / float(a["obs"])) / np.log(y / x)
        for k in ["M2", "M3", "A2", "A3", "S2", "S3"]:
            p = P([0, 1])
            t = float(a["T"])
            g = p * (1 - p) * P(coef("NR", "Cl", t, k)[0]) / (R * t)
            J = ((1 - p) * g.deriv(2)).integ()
            est = 1 + (J(y) - J(x)) / np.log(y / x)
            rows.append(
                dict(
                    window=i,
                    x_lo=x,
                    x_hi=y,
                    kind=k,
                    observed=v,
                    predicted=est,
                    error=est - v,
                )
            )
    save(OUT / "activity_windows.csv", rows)


if __name__ == "__main__":
    lower()
    windows()
