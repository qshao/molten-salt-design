"""Recompute reported metrics from raw predictions and cross-check response integrals."""

from loops import OUT, ROOT, DATA, IDS, R, save, np, ps, read
from response import phase_vertices, offsets
import pandas as pd
from scipy.integrate import quad


def verify():
    records = []
    for n in [11, 12]:
        folder = ROOT / f"cycle{n}" / "results"
        d = pd.read_csv(folder / "temperatures.csv")
        tab = (
            pd.read_csv(folder / "scores.csv").query("panel=='full'").set_index("model")
        )
        historical = d[d.id.str.isnumeric()]
        assert len(d) == 396 * len(tab)
        assert len(historical) == 391 * len(tab)
        for k, g in historical.groupby("model"):
            assert set(g.id.astype(int)) == set(IDS)
            err = g.predicted_K - g.T_K
            assert max(abs(err - g.error_K)) < 1e-8
            a = abs(err)
            p = tab.loc[k]
            syspeak = a.groupby(g.system).max()
            assert (
                abs(p.peak_K - a.max()) < 1e-7
                and abs(p.rms_K - np.sqrt(np.mean(a * a))) < 1e-7
            )
            assert (
                abs(
                    p.equal_system_rms_K
                    - np.sqrt((a * a).groupby(g.system).mean().mean())
                )
                < 1e-7
            )
            assert (
                sum(syspeak < 10) == p.all_pass
                and sum(a < 10) == p.below10
                and sum(a > 40) == p.above40
            )
            records.append(
                dict(
                    cycle=n,
                    model=k,
                    mean_top4=syspeak.nlargest(4).mean(),
                    rms=p.rms_K,
                    peak=p.peak_K,
                )
            )
        assert abs(tab.loc["study38"].peak_K - 60.3149476485) < 1e-6
        tests = pd.read_csv(folder / "derivatives.csv")
        assert tests.gd.max() < 0.001 and tests.Cp.max() < 0.0002
        assert pd.read_csv(folder / "stability.csv").face_Jmol.max() < 0.005
        print(n, len(tab), "complete model scores", len(tests), "state checks")
    save(OUT / "tail.csv", records)
    # Independent verification of path integrals at all 170 vertex trials.
    for r in read(ROOT / "cycle10/results/vertices.csv"):
        m = ps.controls()[r["model"]]
        x, y = [np.array(DATA[int(r[k])].x) for k in ["i", "j"]]
        U = float(r["U"])
        v = y - x
        w = next(a for _, k, a, b in phase_vertices() if k == r["vertex"])

        def integrand(u):
            z = x + u * v
            H = m.state("NKC", "F", z, U).h + R * U * np.diag(1 / z)
            return (w - z) @ H @ v / U

        assert abs(quad(integrand, 0, 1)[0] - float(r["C"])) < 1e-7
    g = pd.read_csv(OUT / "pretest.csv").set_index("model")
    assert (
        len(g) == 27 and min(g.gap) > 0 and min(g.witness) > 0 and min(g.hot_drive) > 0
    )
    assert abs(g.loc["study38", "witness"] - 532.786344) < 1e-6
    f = pd.read_csv(OUT / "splits.csv")
    assert len(f) == 15 * 89 * 2
    assert (f.query('id==741 and model=="diag_4_pol_dist"').split_1pct < 0).sum() == 2
    assert (f.query('model=="study38"').curv > 0).all()
    c = pd.read_csv(OUT / "clone.csv")
    assert c.query('ext=="dist"').dmu.max() < 1e-6
    assert c.query('ext=="half"').dmu.max() > 1000
    for n in [11, 12]:
        d = ROOT / f"cycle{n}" / "results"
        a = pd.read_csv(d / "numerical.csv").query('panel=="all"')
        assert (a.n == 29).all() and (a.widths == 11).all()
        assert len(a) == (36 if n == 11 else 27)
        assert (pd.read_csv(d / "shape_counts.csv").n == 70).all()
    assert pd.read_csv(ROOT / "cycle11/results/intervals.csv").gamma_lower.min() > 0.341
    print(
        "Verified 170 path integrals, trial drives, local instability, clone and comparison tables."
    )


if __name__ == "__main__":
    verify()
