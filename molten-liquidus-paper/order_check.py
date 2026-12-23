"""Verify the order analysis independently using exclusions for each conflicting pair."""

from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
data = root / "results"
t = pd.read_csv(data / "dft_readings.csv", index_col="id")
t.loc["B7", "crystal"] = "KCl"
chosen = pd.read_csv(data / "ordered_readings.csv", index_col="id")
assert chosen.index.is_unique and len(chosen) == 56
audit = pd.read_csv(data / "order_pairs.csv")
ranges = pd.read_csv(data / "order_ranges.csv")
paired = pd.read_csv(data / "order_paired.csv")
t["SEAM"] = pd.read_csv(data / "motion_temperatures.csv", index_col="id").SEAM


def maximum(block, edges):
    # Remove either member of each incompatible pair, retaining every largest solution.
    if not edges:
        return {block}
    a, b = edges[0]
    options = set()
    for k in (a, b):
        options.update(maximum(block - {k}, [pair for pair in edges if k not in pair]))
    return {s for s in options if len(s) == max(map(len, options))}


for panel, flag in [("A", "included_in_article"), ("B", "included_with_SP_diagram")]:
    groups = []
    found = set()
    for (_, phase), b in t[t[flag]].groupby(["system", "crystal"]):
        edges = []
        for i, j in combinations(b.index, 2):
            dx = b.at[i, "x"] - b.at[j, "x"]
            dt = b.at[i, "observed"] - b.at[j, "observed"]
            sign = 1 if phase in ("NaF", "LiF", "LiCl", "NaCl") else -1
            if dx * dt * sign <= 0:
                edges.append((i, j))
                assert i not in chosen.index or j not in chosen.index
                found.add(frozenset((i, j)))
        groups.append([sorted(x) for x in maximum(frozenset(b.index), edges)])
    assert found == {
        frozenset(pair)
        for pair in audit.loc[audit.panel == panel, ["first", "second"]].values
    }
    n = sum(len(g[0]) for g in groups)
    assert n == 79
    for col, name in [
        ("candidate", "DFT-informed"),
        ("SP", "SP"),
        ("FTsalt", "FTsalt"),
        ("SEAM", "SEAM"),
    ]:
        errors = (t[col] - t.observed).abs().to_dict()
        sse = np.zeros(1)
        worst = np.zeros(1)
        number = np.zeros(1, dtype=int)
        for g in groups:
            e = np.array([[errors[i] for i in seq] for seq in g])
            sse = np.add.outer(sse, (e**2).sum(axis=1)).ravel()
            worst = np.maximum.outer(worst, e.max(axis=1)).ravel()
            number = np.add.outer(number, (e < 10).sum(axis=1)).ravel()
        r = ranges.loc[(ranges.panel == panel) & (ranges.model == name)].iloc[0]
        assert n == r.N and len(number) == r.choices
        for key, arr in [
            ("RMSE_K", np.sqrt(sse / n)),
            ("worst_K", worst),
            ("below10", number),
        ]:
            np.testing.assert_allclose(
                [arr.min(), arr.max()], [r["min_" + key], r["max_" + key]], rtol=1e-12
            )
        if col == "candidate":
            base_count, base_sse = number, sse
        elif col in ("SP", "FTsalt"):
            p = paired.loc[(paired.panel == panel) & (paired.reference == col)].iloc[0]
            for key, arr in [
                ("gain_below10", base_count - number),
                ("change_SSE_K2", base_sse - sse),
            ]:
                np.testing.assert_allclose(
                    [arr.min(), arr.max()],
                    [p["min_" + key], p["max_" + key]],
                    rtol=1e-12,
                )
    print(
        "Confirmed", len(number), "ordered selections of", n, "observations in", panel
    )
