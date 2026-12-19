from search import (
    DATA,
    IDS,
    OUT,
    R,
    all_metrics,
    brentq,
    errors,
    evaluate,
    extra,
    library,
    np,
    ps,
    save,
    sys,
    tangent,
    test,
    upper,
)
from compact import small_library


def finalists():
    ms, cost, rows = library()
    return {
        **ps.controls(),
        "join_spread_pos": small_library()[0]["join_spread_pos"],
        **{
            k: ms[k]
            for k in [
                "pos_b4",
                "archive_old_b5_b5",
                "archive_both_log2_half",
                "archive_both_avg3_half",
                "archive_both_b5_half",
                "archive_lc_avg5_apart",
                "archive_lc_log4_half",
                "archive_lc_avg0_half",
                "archive_both_log2_none",
                "archive_both_b5_apart",
            ]
        },
    }


def challenge(ms):
    ref = errors(OUT)
    es = {}
    tab = []
    for k, m in ms.items():
        e = ref[k].copy()
        for i in IDS:
            q = DATA[i]
            x = np.array(q.x)
            if q.a != "F" or "K" not in q.s or "R" not in q.s:
                continue

            def f(t):
                return max(
                    v
                    for v, y in ps.states(
                        q.s, q.a, m(q.s, q.a, x, t), t, "collective"
                    ).values()
                )

            e[i] = brentq(f, 450, 1550) - q.t
        es[k] = e
        tab.append(all_metrics(e, k, "collective", es["study38"]))
    save(OUT / "collective.csv", tab)


def contrasts(ms):
    rows = []
    diag = []
    for name, m in ms.items():
        x, y = [np.array(DATA[i].x) for i in [15, 751]]
        for u in np.linspace(0, 1, 101):
            z = (1 - u) * x + u * y
            t, k = upper(m, "NKC", "F", z)
            rows.append(dict(model=name, u=u, T=t, phase=k))
        for s, a in [("NKR", "F"), ("NKC", "F")]:
            for t in (450.0, 904.15, 1100.0, 1500.0):
                for x in [
                    np.array([i, j, 20 - i - j]) / 20
                    for i in range(1, 19)
                    for j in range(1, 20 - i)
                ] + [
                    np.array([e, e, 1 - 2 * e])
                    for e in [0.001, 0.005, 0.01, 0.02, 0.025, 0.03, 0.035]
                ]:
                    z = m.state(s, a, x, t)
                    V = tangent(x)
                    diag.append(
                        dict(
                            model=name,
                            s=s,
                            T=t,
                            i=x[0],
                            j=x[1],
                            lowest=1 + np.linalg.eigvalsh(V.T @ z.h @ V)[0] / (R * t),
                        )
                    )
    save(OUT / "path.csv", rows)
    save(OUT / "focused.csv", diag)


if __name__ == "__main__":
    ms = finalists()
    if "curves" in sys.argv:
        extra(ms, OUT)
    elif "tests" in sys.argv:
        test(ms, OUT)
        contrasts(ms)
    else:
        evaluate(ms, OUT)
        challenge(ms)
