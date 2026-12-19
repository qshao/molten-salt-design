"""Reconstruct the matched comparisons at 40 mol% LiCl and the heat paths at 59.5 mol%."""

import json
from revision import save, dest
from saltbounds.data import load_json
from saltbounds import matched as m


def main():
    case = load_json(dest / "saturation_curves.json")[0]
    positive = next(
        r
        for r in json.loads((dest / "thermal_curves.json").read_text())
        if r["c"] == 7 and r["name"] == "both"
    )
    outcomes = {}

    def archive(name, rows):
        outcomes[name] = rows
        save(
            name,
            [{k: v for k, v in r.items() if k not in ("grid", "values")} for r in rows],
        )

    info = []
    curves = []
    for limit in (12, 24):
        widths = []
        for mode in ("free", "shared"):
            lo, hi = m.transfer_bounds(mode, limit)
            for mesh in (200, 400):
                rows = m.transfer_examples(mode, limit, mesh)
                curves.extend(rows)
                a, b = (r["mu"] for r in rows)
                assert lo < a < 0 < b < hi
            widths.append((b - a, hi - lo))
            info.append(
                dict(
                    limit=limit,
                    mode=mode,
                    lo=lo,
                    hi=hi,
                    a=a,
                    b=b,
                    inner=b - a,
                    outer=hi - lo,
                )
            )
        (ai, ao), (bi, bo) = widths
        print(limit, "percent contraction", 100 * (1 - bo / ai), 100 * (1 - bi / ao))
    archive("transfer_examples", curves)
    save("transfer_bounds", info)
    archive("fixed_profile", m.same_curve(case))
    save("profile_bounds", m.same_curve_bounds(case))
    archive("interior", [r for mesh in (100, 200, 400) for r in m.interior(mesh)])
    limits, residuals = m.diagnostics(case)
    save("local_margins", limits)
    save("transfer_residuals", residuals)
    save("heat_comparison", m.heat_comparison(case, positive))
    (dest / "matched_curves.json").write_text(json.dumps(outcomes, indent=1) + "\n")


if __name__ == "__main__":
    main()
