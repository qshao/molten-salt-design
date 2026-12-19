"""Activity–liquidus inequality independent of any curvature or associate hypothesis."""

from certify_basin import R, F, J, I, D, iv, fusion, csv, OUT
from itertools import product
from math import log


def run():
    U = J(D("913.15"))
    q = J(R) * U / J(D("96.485"))
    V = J(D("1.74"))
    rows = []
    for px, cal, tol in product((0, 1, 2, 3), (0, 1, 2), (0, 2, 5, 10)):
        # center and horizontal/vertical axis readout stress
        dx = D(px + cal)
        low = (651 - 48 - dx) / 631
        T0 = D("1073.15") - (205 - 22 - dx) * F(500, 426)
        t = J(T0 + tol)
        d = fusion(1, t) / (J(R) * t)
        w = (1 / t - 1 / U) / J(R)
        for mob, bias in [
            ("1", "0"),
            (".9", ".07"),
            (".8", ".07"),
            (".8", ".5"),
            (".8", "1"),
        ]:
            m = J(D(mob))
            loss = J(D(bias))
            H = (d - (V + loss) / (m * q)) / w
            row = dict(
                px=px,
                cal=cal,
                tol=tol,
                xmin=float(low),
                order=low >= D(".95"),
                xstress=float(low - D(".95")),
                Tmax=float(T0 + tol),
                mob=mob,
                bias=bias,
                H_min=float(H.a),
                min_voltage=float((q * d).a),
            )
            for h in [0, 250, 500, 1000, 2000, 5000]:
                a = m * q * (d - h * w) - (V + loss)
                row["gap_" + str(h)] = float(a.a)
            rows.append(row)
    with (OUT / "terminal_emf.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for k in rows:
        if (
            k["bias"] in ("0", ".07")
            and k["mob"] != ".9"
            and k["cal"] == 0
            and k["tol"] == 10
        ):
            print(
                *(
                    k[v]
                    for v in [
                        "px",
                        "xmin",
                        "Tmax",
                        "mob",
                        "H_min",
                        "gap_0",
                        "gap_500",
                        "gap_2000",
                    ]
                )
            )


if __name__ == "__main__":
    run()
