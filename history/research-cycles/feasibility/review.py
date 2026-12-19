"""Recheck the numerical certificates independently of the LP variables."""

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from screen import S, A, R, OUT, ps, DATA, IDS
from construct import ALL, PARENT, C, smooth, width, root_at
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def verify():
    meta = pd.read_csv(OUT.parent.parent / "cycle1/results/event_map.csv")
    nkc = meta[meta.system == "NKC-F"]
    assert set(nkc.id) == set(ALL) and nkc.width_K.isna().all()
    face = pd.read_csv(OUT / "face.csv")
    assert np.all(face["pass"] == 1) and min(face.floor) >= 0.66
    np.testing.assert_array_equal(face.low, np.arange(840, 1050, 10))
    np.testing.assert_array_equal(face.high, face.low + 10)
    assert min(pd.read_csv(OUT / "thermal.csv").lower_Jmol) > 4000
    for suffix, ids in [("", IDS), ("20", ALL)]:
        planes = pd.read_csv(OUT / ("planes" + suffix + ".csv"))
        roots = pd.read_csv(OUT / ("roots" + suffix + ".csv"))
        q = planes[["qN", "qK", "qC"]].values
        assert list(planes.id) == list(ids) and len(q) == len(ids)
        for i, row in enumerate(roots.itertuples()):
            x = np.array(DATA[row.id].x)
            others = np.delete(planes[["qN", "qK", "qC"]].values, i, axis=0)
            y = np.array([DATA[j].x for j in ids if j != row.id])
            assert x @ q[i] > max(0.0, max(others @ x - C * np.log(x / y) @ x)) + width(
                q
            )
            assert all(
                sum(np.delete(x * np.exp(q[i] / C), j)) < np.exp(-width(q) / C)
                for j in range(3)
            )

            def phases(t):
                return ps.states(S, A, PARENT(S, A, x, t) + R * t * q[i], t)

            def drive(t):
                return max(z[0] for z in phases(t).values())

            temp = DATA[row.id].t
            assert drive(temp - 10) > 0 > drive(temp + 10)
            np.testing.assert_allclose(
                brentq(drive, temp - 10, temp + 10), row.root, atol=1e-7, rtol=0
            )
            if row.id == 15:
                states = [phases(temp)[key] for key in ("N", "NK", "KC")]
                assert max(abs(z[0]) for z in states) < 1e-6
                assert min(np.linalg.solve(np.stack([z[1] for z in states]).T, x)) > 0
        # Interior split checks supplement the analytic global bound.
        rng = np.random.default_rng(937)
        for _ in range(160):
            x, y = rng.dirichlet([1, 1, 1], size=2)
            z = (x + y) / 2
            t = rng.uniform(840, 1050)

            def g(a):
                return a @ PARENT(S, A, a, t) / (R * t) + smooth(a, q)[0]

            assert g(z) < (g(x) + g(y)) / 2
    transfer = pd.read_csv(OUT / "transfer.csv")
    results = []
    for label, d in transfer.groupby("model"):
        for name, part in [("all", d), *d.groupby("group")]:
            e = part.error
            results.append(
                dict(
                    model=label,
                    group=name,
                    n=len(e),
                    rms=np.sqrt(np.mean(e**2)),
                    peak=abs(e).max(),
                    passes=(abs(e) < 10).sum(),
                    worst=part.loc[abs(e).idxmax(), "id"],
                )
            )
    table = pd.DataFrame(results)
    print(table.to_string(index=False))
    table.to_csv(OUT / "metrics.csv", index=False)
    assert (
        abs(
            transfer.query('id==751 and model=="study38"').error.iloc[0] + 60.3149476485
        )
        < 1e-6
    )
    assert abs(transfer.query('model=="certificate20"').error).max() < 10
    assert (
        abs(transfer.query('model=="certificate7" and group=="other13"').error).max()
        > 74
    )
    # Direct checks of path bound, limiting thermal assumptions and plot shifts.
    df = pd.read_csv(OUT / "phase_bounds.csv")
    vals = df.query(
        'target==751 and floor==0 and band==0 and model=="study38"', engine="python"
    )
    np.testing.assert_allclose(
        vals.M_above, [5.324510, 26.393956, 45.822033], atol=1e-6
    )
    assert len(pd.read_csv(OUT / "finite.csv")) == 48
    edge = pd.read_csv(OUT / "edge.csv")
    central = edge[(edge.model == "study38") & (edge.eutectic == 851.2)].iloc[0]
    assert 11.91 < central.spread_above < 11.92
    assert 0.507 < central.floor_at_most < 0.509
    shape = pd.read_csv(OUT / "shape.csv")
    nominal = shape.query('model=="study38" and ratio==0.382 and assay==0 and band==0')
    assert 350 < nominal.iloc[0].M_to_avoid_drop < 351
    assert nominal.iloc[0].forced_rise_K > 3.89 and nominal.iloc[1].forced_rise_K < 0
    return transfer


def plot(transfer):
    ink, teal, orange = "#173349", "#017d76", "#b2462b"
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "text.color": ink,
            "axes.labelcolor": ink,
            "font.size": 10,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 4.2), layout="constrained")
    d = pd.read_csv(OUT / "curves.csv").query('cut=="10a" and xNa<=.258')
    a.plot(100 * d.xNa, d["T"], color=teal, lw=2, label="Seven-record construction")
    u = np.linspace(0.17, 0.258, 150)
    y = [
        root_at(np.array([v, (1 - v) * 0.382 / 1.382, (1 - v) / 1.382]), None)[0]
        for v in u
    ]
    a.plot(100 * u, y, color=ink, ls="--", label="Study 38")
    for i in (749, 750, 15, 751):
        x, t = DATA[i].x[0] * 100, DATA[i].t
        a.errorbar(x, t, 10, fmt="o", color=orange, capsize=4, ms=5)
        a.annotate(
            str(i), (x, t), xytext=(-22, 2), textcoords="offset points", color=orange
        )
    a.set(
        title="The disputed rise and fall",
        xlabel="NaF (mol%) at KF/CsF = 0.382",
        ylabel="Last melting temperature (K)",
        ylim=(833, 967),
    )
    a.text(0.03, 0.96, "Bars show the ±10 K target", transform=a.transAxes, va="top")
    a.legend(frameon=False, fontsize=9, loc="upper left", bbox_to_anchor=(0, 0.9))
    x = np.arange(13)
    b.axhspan(-10, 10, color=teal, alpha=0.12)
    for j, (label, name, color) in enumerate(
        [
            ("study38", "Study 38", ink),
            ("certificate7", "Seven-record construction", orange),
        ]
    ):
        e = transfer.query('group=="other13" and model==@label').error
        b.scatter(x + (j - 0.5) * 0.16, e, color=color, s=26, label=name)
    b.axhline(0, lw=0.75, color="0.5")
    b.set_xticks(x, range(755, 768), rotation=50)
    b.set(
        title="Transfer to the remaining 13 records",
        ylabel="Predicted minus reported (K)",
        xlabel="Record ID",
        ylim=(-82, 21),
    )
    b.legend(
        frameon=False,
        fontsize=9,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=2,
    )
    fig.savefig(OUT / "comparison.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "comparison.png", dpi=135)


if __name__ == "__main__":
    plot(verify())
