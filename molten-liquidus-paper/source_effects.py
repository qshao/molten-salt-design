"""Compare three assignments of the temperature scales on the NaF branch."""

from analysis import OUT, LIQUIDS, R
from bounds import minimum
import numpy as np
import pandas as pd

rows = (
    pd.read_csv(OUT / "primary_states.csv", dtype={"id": str})
    .query("system=='NC-F'")
    .copy()
)
rows.loc[rows.id.isin(["57", "69"]), "x"] = 0.400
c = LIQUIDS["NC-F"]["x_e"]
points = rows.set_index("id")
profiles = []
summary = []
for name, lip, dm, knots in [
    ("original", 0, 0, ["57", "68", "55", "66", "64"]),
    ("one", -4, 0, ["57", "68", "55", "64"]),
    ("both", -5, 5, ["66", "64"]),
]:
    z = rows.copy()
    z["observed"] += np.where(z.source == "Lipkina", lip, dm)
    m, seq = minimum("NC-F", 0, z, 24)
    limits = {i: r for r in seq for i in r["id"].split("+")}
    pos = np.array([c, *points.loc[knots, "x"], 1.0])
    values = [0.0]
    for i in knots:
        q = limits[i]
        if i in ("57", "55", "64"):
            v = max(0, q["lo"])
        elif i == "66" and name == "both":
            v = 0
        else:
            v = q["hi"]
        values.append(v)
    values.append(0.0)
    assert abs(sum(abs(np.diff(values))) / 2 - m) < 1e-10
    labels = dict(zip(pos, ["e", *knots, "pure"]))
    x = np.unique(np.r_[pos, np.linspace(c, 1, 1201)])
    j = np.maximum(0, np.searchsorted(pos, x) - 1)
    u = np.log(x / pos[j]) / np.log(pos[j + 1] / pos[j])
    q = np.array(values)[j] + np.diff(values)[j] * u * u * (3 - 2 * u)
    for y, a in zip(x, q):
        profiles.append(dict(case=name, x=y, entropy=-R * a, point=labels.get(y, "")))
    d = np.diff(values)
    turns = np.count_nonzero(np.diff(np.sign(d[d != 0])))
    summary.append(
        dict(case=name, Lipkina=lip, Deadmore=dm, M=m, turns=turns, variation=2 * R * m)
    )
pd.DataFrame(profiles).to_csv(OUT / "source_profiles.csv", index=False)
pd.DataFrame(summary).to_csv(OUT / "source_effects.csv", index=False)

# Table 3 uses the same tolerance as the common-composition calculation.
transcriptions = (
    pd.read_csv(OUT / "states.csv", dtype={"id": str}).query("system=='NC-F'").copy()
)
transcriptions.loc[transcriptions.id.isin(["57", "69"]), "x"] = 0.400
summary = []
for source in ["Lipkina", "Deadmore", "SP_ref49", "combined"]:
    z = (
        transcriptions[transcriptions.source == source]
        if source != "combined"
        else rows
    )
    m, seq = minimum("NC-F", 0, z, 24)
    signs = np.sign([r["step"] for r in seq if abs(r["step"]) > 1.0e-10])
    summary.append(dict(source=source, M=m, reversals=np.count_nonzero(np.diff(signs))))
pd.DataFrame(summary).to_csv(OUT / "series24.csv", index=False)
