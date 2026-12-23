"""Audit branch ordering before joining model temperatures. No regression or deletion."""

from pathlib import Path
from itertools import combinations, product
from math import prod, sqrt
import pandas as pd

out = Path(__file__).resolve().parent / "results"
# A, B, nominal branch boundary from Table S5. Reported phase takes priority.
salts = {
    "LK-Cl": ("LiCl", "KCl", 0.580),
    "LK-F": ("LiF", "KF", 0.510320),
    "NC-Cl": ("NaCl", "CsCl", 0.349753),
    "NC-F": ("NaF", "CsF", 0.238049),
    "NR-F": ("NaF", "RbF", 0.328037),
}
panels = {"A": "included_in_article", "B": "included_with_SP_diagram"}


def conflicts(d):
    records = []
    for (system, solid), group in d.groupby(["system", "solid"]):
        for (i, a), (j, b) in combinations(
            group.sort_values(["y", "observed"], ascending=[True, False]).iterrows(), 2
        ):
            gap = a.observed - b.observed
            dy = b.y - a.y
            if gap < 0 or (dy == 0 and gap == 0):
                continue
            records.append(
                dict(
                    system=system,
                    solid=solid,
                    first=i,
                    second=j,
                    study1=a.study,
                    study2=b.study,
                    x1=a.x,
                    x2=b.x,
                    T1_K=a.observed,
                    T2_K=b.observed,
                    gap_K=gap,
                    kind="same x" if dy == 0 else "reversal",
                    half_gap_K=gap / 2,
                    dx_to_tie=dy / 2,
                    incompatible_below_10K=gap >= 20,
                    order_persists_dx_001=dy > 0.002,
                    order_persists_dx_005=dy > 0.010,
                    reported_width1=a.width,
                    reported_width2=b.width,
                )
            )
    return records


def longest(group):
    # Enumerate all longest strictly increasing chains in each individual branch.
    paths = {}
    for i, v in group.sort_values("y").iterrows():
        prev = [
            chain
            for j, chains in paths.items()
            if group.at[j, "y"] < v.y and group.at[j, "observed"] < v.observed
            for chain in chains
        ]
        n = max(map(len, prev), default=0)
        paths[i] = [p + (i,) for p in prev if len(p) == n] or [(i,)]
    n = max(len(paths[i][0]) for i in paths)
    return [p for chains in paths.values() for p in chains if len(p) == n]


def select():
    d = pd.read_csv(out / "ledger.csv", index_col="id")
    assert d.index.is_unique and len(d) == 114
    for i, r in d.iterrows():
        A, B, c = salts[r.system]
        solid = (
            r.reported_crystal
            if r.reported_crystal in (A, B)
            else (A if r.x > c else B)
        )
        assert r.crystal == solid or (i == "B7" and solid == "KCl")
        d.at[i, "solid"] = solid
        d.at[i, "y"] = r.x if solid == A else 1 - r.x
    d["source_choice"] = ((d.system != "LK-Cl") | d.study.eq("Basin")) & (
        (d.system != "NC-F") | d.study.eq("Lipkina")
    )
    source = d[d.source_choice]
    unresolved = conflicts(source)
    pairs = [(u["first"], u["second"]) for u in unresolved]
    reserved = {i for pair in pairs for i in pair}
    assert (
        len(pairs) == 2
        and len(reserved) == 4
        and all(u["system"] == "NR-F" for u in unresolved)
    )
    d["ordered"] = d.source_choice & ~d.index.isin(reserved)
    d["reason"] = "other series retained for sensitivity"
    d.loc[d.source_choice, "reason"] = "unresolved pair, both reserved"
    d.loc[d.ordered, "reason"] = "retained"
    main = d[d.ordered]
    assert not conflicts(main) and len(main) == 56
    # Independent check without phase labels. Two equal lows may straddle the eutectic.
    for _, g in main.groupby("system"):
        g = g.sort_values("x")
        t = g.observed.to_numpy()
        k = t.argmin()
        j = len(t) - 1 - t[::-1].argmin()
        assert (
            g.x.is_unique
            and j - k <= 1
            and all(t[:k] > t[1 : k + 1])
            and all(t[j:-1] < t[j + 1 :])
        )
    sets = {"ordered": main.index.tolist(), "source_choice": source.index.tolist()}
    for p in product(*pairs):
        ids = sets["ordered"] + list(p)
        assert len(ids) == 58 and not conflicts(d.loc[ids])
        sets["retain_" + "_".join(p)] = ids
    comparisons = []
    chains = {}
    for panel, flag in panels.items():
        t = d[d[flag]]
        assert len(t) == 104 and source.index.isin(t.index).all()
        sets["full_" + panel] = t.index.tolist()
        for row in conflicts(t):
            comparisons.append(dict(panel=panel, **row))
        chains[panel] = [longest(g) for _, g in t.groupby(["system", "solid"])]
    audit = pd.DataFrame(comparisons)
    assert not (
        audit["first"].isin(main.index) & audit["second"].isin(main.index)
    ).any()
    audit.to_csv(out / "order_pairs.csv", index=False)
    d.to_csv(out / "order_decisions.csv")
    main.to_csv(out / "ordered_readings.csv")
    return d, sets, chains


def evaluate(d, sets, chains):
    values = pd.read_csv(out / "dft_readings.csv", index_col="id")
    assert (
        values.index.equals(d.index)
        and values.observed.equals(d.observed)
        and values.x.equals(d.x)
    )
    assert values.working.equals(d.source_choice)
    values["SEAM"] = pd.read_csv(out / "motion_temperatures.csv", index_col="id").SEAM
    scores = []
    ranges = []
    for col, label in [
        ("candidate", "DFT-informed"),
        ("SP", "SP"),
        ("FTsalt", "FTsalt"),
        ("SEAM", "SEAM"),
        ("local", "diagram"),
    ]:
        errors = abs(values[col] - d.observed)
        assert errors.notna().all()
        for key, ids in sets.items():
            frame = d.loc[ids]
            for sys, g in [("all", frame), *frame.groupby("system")]:
                if sys == "all" and col == "local":
                    continue
                e = errors[g.index]
                scores.append(
                    dict(
                        selection=key,
                        system=sys,
                        model=label
                        if col != "local"
                        else values.loc[g.index[0], "diagram"],
                        N=len(e),
                        RMSE_K=(e**2).mean() ** 0.5,
                        worst_K=e.max(),
                        worst_id=e.idxmax(),
                        below10=(e < 10).sum(),
                    )
                )
        if col == "local":
            continue
        for panel, branches in chains.items():
            # Independent branches. Min/max of summed squared errors and counts add.
            # For the largest deviation, take the maximum across branch extrema.
            n = sum(len(b[0]) for b in branches)
            errs = [[[errors[i] for i in seq] for seq in b] for b in branches]
            row = dict(panel=panel, model=label, N=n, choices=prod(map(len, branches)))
            for name, op in [("min", min), ("max", max)]:
                row[name + "_RMSE_K"] = sqrt(
                    sum(op(sum(v * v for v in seq) for seq in b) for b in errs) / n
                )
                row[name + "_worst_K"] = max(op(max(seq) for seq in b) for b in errs)
                row[name + "_below10"] = sum(
                    op(sum(v < 10 for v in seq) for seq in b) for b in errs
                )
            ranges.append(row)
    pd.DataFrame(scores).to_csv(out / "order_comparisons.csv", index=False)
    pd.DataFrame(ranges).to_csv(out / "order_ranges.csv", index=False)
    # Pairwise differences always use the identical selection for both equations.
    comparisons = []
    delta = values.candidate - values.observed
    for panel, branches in chains.items():
        for ref in ["SP", "FTsalt"]:
            e = values[ref] - values.observed
            result = dict(panel=panel, reference=ref)
            for name, change in [
                (
                    "gain_below10",
                    (abs(delta) < 10).astype(int) - (abs(e) < 10).astype(int),
                ),
                ("change_SSE_K2", delta**2 - e**2),
            ]:
                for label, op in [("min", min), ("max", max)]:
                    result[label + "_" + name] = sum(
                        op(sum(change[i] for i in seq) for seq in b) for b in branches
                    )
            comparisons.append(result)
    pd.DataFrame(comparisons).to_csv(out / "order_paired.csv", index=False)
    print(pd.DataFrame(ranges).round(3).to_string(index=False))
    print(
        pd.DataFrame(scores)
        .query("system=='all' and model=='DFT-informed'")
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    evaluate(*select())
