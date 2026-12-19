"""Diagnostic path at nominal feeds, without assuming common event identity."""

from finalists import shortlist, OUT, DATA, np, save
from tree import upper


def contrast():
    x, y = [np.array(DATA[i].x) for i in [15, 751]]
    rows = []
    summary = []
    for name, m in shortlist().items():
        segment = []
        for u in np.linspace(0, 1, 101):
            z = x + (y - x) * u
            t, k = upper(m, "NKC", "F", z)
            segment.append(
                dict(model=name, u=u, xNa=z[0], xK=z[1], xCs=z[2], T=t, phase=k)
            )
        rows.extend(segment)
        delta = segment[-1]["T"] - segment[0]["T"]
        obs = DATA[751].t - DATA[15].t
        summary.append(
            dict(
                model=name,
                observed=obs,
                required_gt=obs - 20,
                predicted=delta,
                switches=sum(
                    a["phase"] != b["phase"] for a, b in zip(segment, segment[1:])
                ),
                max_abs_floor=abs(obs - delta) / 2,
            )
        )
    save(OUT / "contrast.csv", summary)
    save(OUT / "segment.csv", rows)


if __name__ == "__main__":
    contrast()
