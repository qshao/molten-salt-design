"""Activity at a third temperature from two endpoints with a partial excess Cp ceiling."""

from check_absolute import OUT, J, F, D, q, I, R, pure, lower, log, csv, iv
from itertools import product


def run():
    Z = D("913.15")
    rows = []
    for px, dx, extra, loss in product(
        [0, 1, 2, 3, 4], map(D, [0, ".001", ".005"]), [2, 10], [0, 50]
    ):
        A = D("1073.15") - F((183 - px) * 500, 426) + extra
        x = F(603 - px, 631) - dx
        z = D(".95") + dx
        comp = J(0) if x >= z else log(J(z / x))
        a = (pure("L", J(A)) - loss) / (R * J(A))
        for U in map(D, [1000, "1070.51", 1100, 1200]):
            p = (1 / Z - 1 / U) / (1 / A - 1 / U)
            r = J(p)
            d = r * log(J(A)) + (1 - r) * log(J(U)) - log(J(Z))
            assert d > 0 and 0 < r < 1
            for L in [0, 24, 100, 400, 1000, None]:
                # z argument for the phase-composition at U is K fraction. To
                # combine with the upper phase test, also need the higher x bound.
                xmax = F(603 + px, 631) + dx
                w = 1 - xmax
                u = 0 if L is None else lower(w, F(L))
                for m in [0] if x >= z else [1, 2, 4]:
                    measured = r * a + (1 - r) * u - m * comp
                    for f, o in [(1, 0), (".8", ".07"), (".8", ".5")]:
                        bound = J(D("1.74") + D(o)) / (J(D(f)) * q)
                        needed = (measured - bound) * R / d
                        obs = J(D(f)) * q * measured
                        rows.append(
                            dict(
                                px=px,
                                dx=float(dx),
                                extra=extra,
                                A=float(A),
                                U=float(U),
                                x=float(x),
                                xmax=float(xmax),
                                L=L if L is not None else "none",
                                M=m,
                                f=f,
                                o=o,
                                loss=loss,
                                dp=float(d.a),
                                weight=float(r.a),
                                partial_Cp_needed=float(needed.a),
                                min_mV0=float(obs.a),
                                min_mV1=float((obs - J(D(f)) * q * d / R).a),
                            )
                        )
    with (OUT / "thermal_chord.csv").open("w") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if (
            r["extra"] == 10
            and r["px"] in (0, 2, 3, 4)
            and r["L"] in (24, 100, 400, "none")
            and r["U"] == 1070.51
            and r["M"] in (0, 2)
            and r["f"] == ".8"
            and r["o"] == ".07"
            and r["loss"] == 0
            and r["dx"] == 0
        ):
            print(
                r["px"],
                r["L"],
                round(r["partial_Cp_needed"], 3),
                round(r["min_mV1"], 3),
            )


if __name__ == "__main__":
    run()
