from modes import five, HERE, np, ps, save
from multiprocessing import Pool


def run(task):
    name, m = task
    rows = []
    for i, s, a, x, t in ps.series():
        if len(s) < 3:
            continue
        ts = np.arange(400, 1551, 25)
        d = np.array(
            [max(d for d, y in ps.states(s, a, m(s, a, x, T), T).values()) for T in ts]
        )
        rows.append(
            dict(
                model=name,
                id=i,
                system=s + "-" + a,
                cold=d[0],
                hot=d[-1],
                boundary_fail=int(d[0] <= 0 or d[-1] >= 0),
                switches=np.count_nonzero(np.diff(d >= 0)),
                max_increase=max(np.diff(d)),
                max_drive=max(d),
            )
        )
    return rows


if __name__ == "__main__":
    with Pool(4) as pool:
        save(HERE / "results/crossings.csv", sum(pool.map(run, five().items()), []))
