"""Late retrieved DOE calorimetry and onset. Distinguish scatter, calibration and extrapolation."""

from local import contact, pure, parent, drive, np, pd, R, OUT, brentq
from scipy.integrate import quad

tc = np.array([425.0, 440.0, 460.0, 470.0, 485.0, 500.0, 515.0, 530.0])
T = tc + 273.15
cp = np.array([65.15, 63.30, 62.80, 62.74, 62.35, 61.85, 61.71, 61.48])
sd = np.array([0.43, 0.75, 1.07, 1.23, 0.99, 0.28, 0.08, 0.47])
r = contact(7)


def pureCp(t, x):
    return (1.0 - x) * 73.597 + x * (67.693 - 0.00946 * (t - 600.0))


def excess(t, x, kind):
    if kind == "zero":
        return 0.0
    return parent(r, kind, x, t).cp


def onset(k):
    # simultaneous pure terminal zero of drives
    from scipy.optimize import root

    def F(a):
        x, t = a
        return [drive(r, s, x, t, k) for s in (0, 1)]

    ans = root(F, [0.585, 628.0])
    assert ans.success and max(abs(np.array(ans.fun))) < 1.0e-8
    return tuple(ans.x)


def metrics(y, x, k):
    e = y - cp
    return dict(
        x=x,
        model=k,
        avg=np.trapezoid(y, T) / (T[-1] - T[0]),
        rms=np.sqrt(np.mean(e * e)),
        worst=max(abs(e)),
        within_sd=np.sum(abs(e) <= sd),
        within5=np.sum(abs(e) <= 0.05 * cp),
        within15=np.sum(abs(e) <= 0.15 * cp),
        within15_sd=np.sum(abs(e) <= 0.15 * cp + sd),
        shift=min(e / cp),
        max_shift=max(e / cp),
        common_low=max((y - sd) / cp - 1.0),
        common_high=min((y + sd) / cp - 1.0),
    )


def capacity_rows(E, b, t, A, U):
    p = b / E
    w = (1 - b) / (1 - E)

    def density(v):
        a = p * (1 / v - 1 / U)
        c = 0.0
        if v < A:
            a -= w * (1 / v - 1 / A)
        else:
            c = 1 / A - 1 / v
        assert min(a, c) >= -1e-12
        return t * np.array([a, c])

    def area(f, l, h):
        return quad(
            f, l, h, epsabs=1e-7, points=[v for v in [A, *T, 852.0] if l < v < h]
        )[0]

    def j(v):
        return density(v).sum()

    total = area(j, t, U)
    center = area(j, T[0], T[-1])
    center_e = area(lambda v: density(v)[0], T[0], T[-1])
    center_b = center - center_e
    tar = 80.46

    def series(v, x):
        return np.interp(v, T, x)

    rows = []
    for mode, y in [
        ("raw", cp),
        ("5pct", cp * 1.05),
        ("15pct", cp * 1.15),
        ("15pct_plus_sd", cp * 1.15 + sd),
    ]:
        u = area(lambda v: j(v) * series(v, y), T[0], T[-1])

        def gap(cap):
            skipped = area(j, t, T[0]) + area(j, T[-1], 852.0)
            return (tar * total - u - cap * skipped) / area(j, 852.0, U)

        rows.append(
            dict(
                mode=mode,
                target=tar,
                center_share=center / total,
                eu_share=center_e / total,
                b_share=center_b / total,
                center=u / center,
                other=(tar * total - u) / (total - center),
                hot_janz=gap(74.916612),
                hot80=gap(80.0),
            )
        )
    for k in ["sp", "mol"]:
        cw = area(
            lambda v: sum(
                u * (pureCp(v, y) + excess(v, y, k)) for u, y in zip(density(v), [E, b])
            ),
            t,
            U,
        )
        rows.append(dict(mode=k, target=tar, modeled=cw / total))
    return rows


def run():
    rows = []
    a = []
    for x in [0.593, 0.583, 0.593 / 1.01, 0.582, 0.595]:
        for k in ["sp", "mol", "regular6"]:
            y = pureCp(T, x) + np.array(
                [excess(t, x, k) if k != "regular6" else 24.0 * x * (1 - x) for t in T]
            )
            rows.append(metrics(y, x, k))
            for ti, q, u, v in zip(T, cp, sd, y):
                a.append(dict(x=x, model=k, T=ti, obs=q, sd=u, pred=v, error=v - q))
    df = pd.DataFrame(rows)
    print(df.head(3).round(4).to_string(index=False))
    df.to_csv(OUT / "inl_scores.csv", index=False)
    pd.DataFrame(a).to_csv(OUT / "inl_points.csv", index=False)
    d = []
    for k in ("mol", "sp", "cal"):
        x, t = onset(k)
        d.append(dict(kind=k, x=x, T=t, error=t - 627.05, obs=627.05, repeat=0.45))
    for k in ["basin", "joint"]:
        df = pd.read_csv(
            OUT / ("basin_curve.csv" if k == "basin" else "joint_curve.csv")
        )
        row = df.loc[df["T"].idxmin()]
        d.append(
            dict(
                kind=k,
                x=row.x,
                T=row["T"],
                error=row["T"] - 627.05,
                obs=627.05,
                repeat=0.45,
            )
        )
    print(pd.DataFrame(d))
    pd.DataFrame(d).to_csv(OUT / "inl_onset.csv", index=False)
    rows = capacity_rows(0.582, 0.595, 625.15, 646.15, 1070.51)
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    pd.DataFrame(rows).to_csv(OUT / "inl_cycle.csv", index=False)


if __name__ == "__main__":
    run()
