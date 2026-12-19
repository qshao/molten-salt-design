"""Continuous exclusion under the target temperature window at the invariant."""

from check_equal import I, Pair, prepare, test, hull, down, up, pd, OUT


def run():
    rows = []
    for k in range(1000):
        center = I("841.2") + I(2 * k + 1) / 100
        o = Pair(anchor_t=float(center.mid))
        info = prepare(o, hull([center - I(".01"), center + I(".01")]))
        for binary, size in [(True, 12), (False, 4)]:
            for n in range(1, size + 1):
                r = test(o, n, binary, info)
                r["bin"] = k
                if not r["excluded"]:
                    print("open", r, flush=True)
                rows.append(r)
        if k % 100 == 0:
            print(k, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(
        OUT / "equal_temperature.csv.gz",
        index=False,
        compression=dict(method="gzip", mtime=0),
    )
    tab = (
        df.groupby(["binary", "n"])
        .agg(
            cells=("bin", "size"),
            excluded=("excluded", "sum"),
            moment_failures=("reason", lambda u: sum(u != "tilt")),
            max_drive=("drive_upper", "max"),
        )
        .reset_index()
    )
    tab.to_csv(OUT / "equal_temperature_summary.csv", index=False)
    print(tab)
    assert df.excluded.all()


if __name__ == "__main__":
    run()
