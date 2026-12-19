"""Independent calorimetry, high-temperature electrode and last-melting compatibility."""

from certify_basin import F, D, J, I, iv, R, fusion, OUT, csv
from dropcontrast import X, T, value, check
from itertools import product
from functools import lru_cache

A0 = D("913.15")
V = D("1.74")
U = T[1]
q = R * A0 / D("96.485")


@lru_cache(None)
def thermal(A):
    a = J(A)
    y = J(A0)
    h = (1 / a - 1 / y) / J(R)
    dt = J(U) - iv.log(y / a) / (h * J(R))
    assert dt > 0
    return h, dt, fusion(1, a) / (J(R) * a)


def cross(pid, px, assay, emferr, extra, cap, slope, cp, heatstress, factor, offset):
    # x is lower LiCl fraction of the historical melting composition, z largest electrode x.
    if pid == "B1":
        x = D(".9") - assay
        A = D("841.15") + extra
    else:
        x = F(603 - px, 631) - assay
        A = D("1073.15") - F((183 - px) * 500, 426) + extra
    z = D(".95") + emferr
    assert max(X) + heatstress < x <= 1 and z < 1
    # h''' bound via exact centroid gap to the right triangular kernel. Minimum partial
    # bound throughout xtrue>=x since 2*sep>(1-x)*2/3 also at this left endpoint.
    W = value(heatstress, -1) - 100  # further 100 J/mol contrast loss
    sep = (2 * x + 1 - sum(X)) / 3 + heatstress
    assert sep > (1 - x) / 3 and W < 0
    B = (1 - x) ** 2 * (-W + slope * sep / 2)
    h, delta, d = thermal(A)
    maxCp = J(cp * (1 - x) ** 2 / 2)
    Bh = J(B) + delta * maxCp
    # At A and U use highest adverse pure-liquid error as additional shift if needed.
    atz = d - h * Bh
    m = I(0) if x >= z else iv.log(J(z / x))
    limit = J((V + offset) / (q * factor))
    gap = atz - limit
    e = gap - cap * m
    score = e * J(factor * q)
    cpNeeded = (d - limit - cap * m - J(B) * h) / (h * delta)
    demand = (d - limit - cap * m) / h
    g = (1 - x) ** 2 * sep / 2
    hreq = (d - limit - cap * m - h * (J(B - g * slope) + maxCp * delta)) / (h * J(g))
    return dict(
        point=pid,
        px=px,
        dx=float(assay),
        electrode_dx=float(emferr),
        allow_K=float(extra),
        x=float(x),
        ze=float(z),
        order=x >= z,
        A=float(A),
        heat_dx=float(heatstress),
        M=cap,
        third=slope,
        Cp_curv=cp,
        f=float(factor),
        o=float(offset),
        B1070=float(B),
        Cp=float(maxCp.b),
        thermal_span=float(delta.b),
        B=float(Bh.b),
        demand_B=float(demand.a),
        minCp=float(cpNeeded.a),
        minThird=float(hreq.a),
        minM=float((gap / m).a) if x < z else None,
        minV=float((J(q) * (atz - cap * m)).a),
        gap_mV=float(score.a),
        pure_slack_J=float((e * J(R * A)).a),
        excluded=bool(e > 0),
    )


def run():
    rows = []
    cases = []
    for px in (0, 2, 3, 4, 5):
        for assay in [0, ".001", ".005"]:
            for obs in [0, ".001", ".005"]:
                cases.append(("157", px, D(assay), D(obs), 10))
    for assay in [0, ".005"]:
        for i in (2, 10):
            cases.append(("B1", 0, D(assay), D(assay), i))
    for e in (D(0), D(".005")):
        check(e, -1)
    for row, (L, C), S, (f, o), M in product(
        cases,
        [
            (0, 0),
            (100000, 0),
            (100000, 80),
            (100000, 240),
            (300000, 240),
            (1000000, 500),
        ],
        [0, ".005"],
        [(1, 0), (".8", ".07"), (".8", ".5")],
        [1, 2, 4],
    ):
        if (
            row[0] == "157"
            and F(603 - row[1], 631) - row[2] >= D(".95") + row[3]
            and M != 1
        ):
            continue
        rows.append(cross(*row, M, L, C, D(S), D(f), D(o)))
    with (OUT / "transport_heat.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if (
            r["third"] == 100000
            and r["Cp_curv"] == 240
            and r["heat_dx"] == 0.005
            and r["f"] == 0.8
            and r["o"] == 0.07
            and r["dx"] == r["electrode_dx"]
            and r["allow_K"] == 10
            and r["M"] == 1
        ):
            print(
                *(
                    round(r[v], 4) if r[v] else "-"
                    for v in [
                        "x",
                        "dx",
                        "px",
                        "B1070",
                        "B",
                        "demand_B",
                        "minCp",
                        "minThird",
                        "minM",
                        "minV",
                        "gap_mV",
                        "pure_slack_J",
                    ]
                )
            )
    print(len(rows))


if __name__ == "__main__":
    run()
