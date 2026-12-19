"""Assert conclusions against regenerated tables and the frozen controls."""

import pandas as pd
import numpy as np
from analyse import HERE, INPUT, OUTPUT

cp = pd.read_csv(INPUT / "cp135.csv")
for salt, n, runs in [("FLiNaK", 106, 4), ("NaCl-KCl", 30, 3)]:
    g = cp[cp.salt == salt]
    y = g.filter(regex="^run").dropna(axis=1).to_numpy()
    assert y.shape == (n, runs)
    for name, z in [
        ("mean", y.mean(1)),
        ("sd_sheet", y[:, :3].std(1)),
        ("sd_population", y.std(1)),
        ("sd_sample", y.std(1, ddof=1)),
    ]:
        np.testing.assert_allclose(g[name], z, atol=1e-10)
scan = pd.read_csv(INPUT / "scans135.csv")
assert len(scan) == 12 and scan.same_trace_as.count() == 1
np.testing.assert_allclose(scan.groupby("salt").span_K.mean(), [21.2, 14.15])
m = pd.read_csv(OUTPUT / "cp.csv").query('composition=="nominal" and salt=="FLiNaK"')
for name, sign in [("135_matched", -1), ("ANL", 1)]:
    d = m[m.source == name].pivot(index="ref", columns="model", values="RMS")
    assert len(d) == 3 and ((d.study38 - d.SP) * sign > 0).all()
z = m.query('model=="study38" and buffer==10 and ref=="Tm"').iloc[0]
assert (z.n, z.within, z.within_sheet) == (95, 31, 17)
v = pd.read_csv(OUTPUT / "volume.csv")
assert (len(v), v.scale_resolved.sum(), v.stress_resolved.sum()) == (33, 28, 4)
r = pd.read_csv(OUTPUT / "capacity.csv")
assert len(r) == 5 and (r.drive751 < 0).all() and (r.drive524 > 0).all()
assert (r.filter(regex="^min_curv") > 0).all().all()
assert (r[r.project].Na_contrast_change_Jmol.abs() < 1.02).all()
ctrl = pd.read_csv(HERE.parent / "cycle10/results/activities.csv").iloc[0]
np.testing.assert_allclose(r.iloc[0].Na_gap_Jmol, ctrl.dmu_needed_Jmol)
baseline = pd.read_csv(HERE.parent / "cycle12/results/scores.csv").iloc[0]
assert baseline.n == 391 and baseline.below10 == 245 and baseline.peak_id == 751
assert len(pd.read_csv(OUTPUT / "fusion.csv")) == 6
print(
    "Verified source summaries, rankings, volume stresses, single-feed failures and baseline."
)
