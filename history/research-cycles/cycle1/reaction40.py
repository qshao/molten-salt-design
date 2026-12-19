"""How much stabilization is necessary to allow an LKR eutectic?"""

import numpy as np
from context40 import R, DATA, OUT, save, read, PLAN
from common_facet import plane
from coexist36 import upper_fraction


def run():
    rows = []
    for i in (517, 523):
        q = DATA[i]
        for band in [0, 10, 20]:
            lo, hi = q.t - band, q.t + band
            # D decreases on the entire range, see common_facet and coexist36.
            dmin = plane(hi)[2]
            for eps in [0, 0.0025, 0.005, 0.01, 0.02]:
                # TV displacement eps. Max R/(K+R) by moving K to R.
                u = (q.x[2] + eps) / (q.x[1] + q.x[2])
                # max mu_R(Y) at Tlo, u_max since H_yy>0.
                m = R * lo * np.log(u) + 2500 * (1 - u) ** 2
                g = (dmin - m) / 2
                need = upper_fraction(lo, dmin)
                assert need > u
                rows.append(
                    dict(
                        id=i,
                        temperature_band_K=band,
                        tv=eps,
                        Rb_fraction_max=u,
                        Rb_needed_lower=need,
                        D_lower_Jmol=dmin,
                        Rb_potential_max_Jmol=m,
                        stabilization_needed_Jmol=g,
                        min_tv=(q.x[1] + q.x[2]) * need - q.x[2],
                    )
                )
    save(OUT / "reaction40.csv", rows)
    endpoints = []
    for r in read(PLAN / "diagnosis.csv"):
        i = int(r["id"])
        if i not in [517, 523, 524]:
            continue
        low, high = [float(r[k]) for k in ["solidus_K", "liquidus_K"]]
        t = DATA[i].t
        endpoints.append(
            dict(
                id=i,
                solid=r["model"],
                T_K=t,
                solidus=low,
                liquidus=high,
                first_error=low - t,
                last_error=high - t,
                span=high - low,
                first_pass=int(abs(low - t) < 10),
                last_pass=int(abs(high - t) < 10),
            )
        )
    save(OUT / "endpoint40.csv", endpoints)
    for r in rows:
        if r["tv"] in (0, 0.02) and r["temperature_band_K"] == 10:
            print(*r.values())


if __name__ == "__main__":
    run()
