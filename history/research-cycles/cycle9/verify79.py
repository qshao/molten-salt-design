"""Check scores, limiting behavior and curvature integrals independently."""

from checks import finalists
from search import OUT, D9, DATA, IDS, np, R, upper, save
from curvature import anchor, Curve
from scipy.integrate import quad
from edges import shell
import pandas as pd


def verify():
    records = []
    for n in [7, 8, 9]:
        folder = D9.parent / f"cycle{n}" / "results"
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
    # Independent Green function integral of the interpolated curvature.
    for s, a in [("LC", "Cl"), ("LR", "F"), ("NK", "F"), ("NC", "F")]:
        for k in ("ME", "SL", "ML", "SE"):
            T, g, d = anchor(s, a, k[0])
            t = 824.0
            for u in [0.05, 0.21, 0.60, 0.95]:
                y = T / t
                f = (
                    np.log(g) + (y - 1) * d / g
                    if k[-1] == "E"
                    else np.log(g + (y - 1) * d)
                )

                def F(z):
                    q = z * (1 - z)
                    return (
                        R
                        * t
                        * np.expm1(q * 4.5 * ((2 - 3 * z) * f[0] + (3 * z - 1) * f[1]))
                        / q
                    )

                mu = np.array(
                    [
                        -quad(lambda z: (1 - z) * F(z), u, 1)[0],
                        -quad(lambda z: z * F(z), 0, u)[0],
                    ]
                )
                x = np.array([u, 1 - u])
                assert max(abs(mu - Curve((s, a), k).state(s, a, x, t).mu(x))) < 1e-6
    # Compare active derivatives against the equal-weight limiting case.
    for x in [(0.21, 0.05, 0.74), (0.1, 0.2, 0.3, 0.4)]:
        z = shell(x, "free", 1)[0].g
        assert (
            abs(
                z
                + np.log1p(
                    30
                    * sum(
                        x[i] * x[j] * x[k] ** 4
                        for k in range(len(x))
                        for j in range(k)
                        for i in range(j)
                    )
                )
            )
            < 1e-10
        )
        for kind in ("join", "apart", "both"):
            val, res, _ = shell(x, kind, 1)
            assert z <= val.g <= 0 and res < 2e-11
    for kind in ["", "core/"]:
        r = pd.read_csv(OUT / (kind + "screen.csv"))
        assert len(r) == (176 if kind else 1000)
        for _, p in r.iterrows():
            if p.model in tab.index:
                for v in [
                    "rms_K",
                    "peak_K",
                    "equal_system_rms_K",
                    "below10",
                    "above40",
                ]:
                    assert abs(p[v] - tab.loc[p.model, v]) < 1e-6
        if not kind:
            assert r.bound.min() > 360 and r.contrast_K.max() < 13
    assert abs(tab.loc["archive_both_log2_half"].peak_K - 50.15127) < 0.0001
    # Recompute unmodified and modified samples directly, including composition-sensitive keys.
    for name, m in finalists().items():
        ref = historical[historical.model == name].set_index("id")
        for i in (8, 15, 432, 515, 520, 523, 524, 751):
            q = DATA[i]
            t, phase = upper(m, q.s, q.a, np.array(q.x))
            assert abs(t - ref.loc[str(i)].predicted_K) < 1e-6
    print("Integral, shell, direct roots and search replay checks passed.")


if __name__ == "__main__":
    verify()
