"""Compare mixed energy and entropy changes on one interval, plus width stresses."""

from interval41 import RR
from strip import values
from context41 import save, OUT
from itertools import product


def run():
    rows = []
    for name, phase in product(["study38", "SP"], [False, True]):
        for j, more in [(523, 0), (517, 0), (523, 10), (517, 10)]:
            r = values(name, phase, 10, more, j)
            for dh in [-2000.0, 0.0, 2000.0, 5000.0, 10000.0, 15000.0]:
                k = (r["hot"] - r["cold"]) / r["cold"]
                rows.append(
                    dict(
                        model=name,
                        phase=r["crystal"],
                        low=j,
                        extra_523=more,
                        deltaH=dh,
                        min_reduction=r["enthalpic_gap"] - dh * k,
                        min_fraction=(r["enthalpic_gap"] - dh * k) / r["liquid_bend"],
                        curvature_ceiling=(
                            r["solid_bend"] + (r["actual_enthalpy"] + dh) * k
                        )
                        / (float(RR.mid) * r["hot"] * r["constant"]),
                    )
                )
    save(OUT / "strip_trade.csv", rows)
    limits = []
    for name, phase in product(["study38", "SP"], [False, True]):
        for j in [523, 517]:
            for what, key in [("energy", "entropic_gap"), ("entropy", "enthalpic_gap")]:
                u, v = 400, 2200
                while v - u > 1:
                    m = (u + v) // 2
                    if values(name, phase, m / 100, 0, j)[key] > 0:
                        u = m
                    else:
                        v = m
                a, b = [values(name, phase, k / 100, 0, j)[key] for k in [u, v]]
                assert a > 0 > b
                limits.append(
                    dict(
                        model=name,
                        phase="collective" if phase else "regular",
                        low=j,
                        only_change=what,
                        band_excluded=u / 100,
                        positive_gap=a,
                        band_inconclusive=v / 100,
                        negative_gap=b,
                    )
                )
    save(OUT / "strip_thresholds.csv", limits)
    return limits


if __name__ == "__main__":
    for r in run():
        print(
            *(r[k] for k in ("model", "phase", "low", "only_change", "band_excluded"))
        )
