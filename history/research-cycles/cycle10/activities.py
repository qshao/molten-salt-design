"""Turn the necessary composition contrast into a trial-specific activity ratio."""

from response import OUT, read, save, DATA, R, np, ps, phase_vertices


def compute():
    rows = []
    for r in read(OUT / "vertices.csv"):
        if (r["i"], r["j"]) != ("15", "751"):
            continue
        m = ps.controls()[r["model"]]
        L, U, C, Q = map(float, [r["L"], r["U"], r["C"], r["Q"]])
        w = next(w for _, v, w, b in phase_vertices() if v == r["vertex"])
        x, y = [np.array(DATA[i].x) for i in (15, 751)]
        d = m("NKC", "F", y, U) - m("NKC", "F", x, U)
        assert abs(w @ d / U - C) < 1e-8
        rows.append(
            dict(
                model=r["model"],
                vertex=r["vertex"],
                U=U,
                activity_ratio=np.exp(C / R),
                ratio_required_above=np.exp(Q / R),
                dmu_needed_Jmol=U * (Q - C),
                holding_C_enthalpy_below_kJmol=C / (1 / L - 1 / U) / 1000,
            )
        )
    save(OUT / "activities.csv", rows)


if __name__ == "__main__":
    compute()
