"""Transferred necessary conditions and negative controls. No coefficient optimization."""

from itertools import permutations
import numpy as np
import pandas as pd
from scipy.special import rel_entr
from scipy.optimize import brentq
from audit import DATA, HERE, OUT, MODELS, R, p, d, factors, families, drive, invariant

DB = pd.read_csv(HERE.parents[1] / "research-plan/records.csv").set_index("id")
GROUPS = {
    "8a": list(range(722, 737)),
    "8b": list(range(737, 749)),
    "Kang": list(range(659, 674)),
    "10": list(range(749, 768)),
}


def vertices(s):
    yield from [(k, w, 0) for k, w in zip(s, np.eye(len(s)))]
    for i, j, H, c in families[s]:
        e = np.eye(len(s))
        yield s[j] + s[i], e[i] * (1 - c) + e[j] * c, H * c
    if s == "LKC":
        yield "LC", np.array([0.5, 0, 0.5]), 0


def pair(i, j, model, group, anchor=False):
    a, b = DATA[i], DATA[j]
    s = a.s
    x, y = np.array(a.x), np.array(b.x)
    L, U = a.t + (0 if anchor else 10), b.t - 10
    assert U > L and s == b.s
    h = p(s, x, L, model) - p(s, x, U, model)
    gain = p(s, y, U, model) - p(s, x, U, model)
    shift = d(s, L) - d(s, U)
    z = 1 / L - 1 / U
    rows = []
    for key, w, H in vertices(s):
        Q = w @ (h + shift) - H * z / R if key != "LC" else w @ h + 22300 * z / R
        ell, f, f0 = factors(x, y, w)
        # Ignore directions that cannot gain at any finite ceiling.
        if f < 1e-13:
            assert w @ gain < 1e-10

        def bound(B):
            target = Q - B * z / R
            return 0 if target < 0 else (target / f if f > 1e-13 else np.inf)

        rows.append((key, bound(0), bound(5000), bound(10000), w @ gain - Q))
    which, M = min(((r[0], r[1]) for r in rows), key=lambda r: r[1])
    max_gain = max(r[4] for r in rows)
    rec = dict(
        group=group,
        model=model,
        i=i,
        j=j,
        limiting=which,
        M=M,
        M5=min(r[2] for r in rows),
        M10=min(r[3] for r in rows),
        margin_R=max_gain,
        anchor=anchor,
    )
    if anchor:
        # At the proposed invariant use the complete tangent instead of assuming
        # that every solid could start with zero drive.
        if s == "LKC":
            c = d(s, L)
            q = np.array([-c[0], -c[1], 2 * (-22300 + 18.011 * L) / (R * L) + c[0]])
            assert np.allclose([drive(s, q, L)[k] for k in ("L", "K", "LC")], 0)
            assert max(drive(s, q, L).values()) < 1e-10
            assert np.allclose(
                np.array([0.21, 0.30, 0]) + np.array([0.245, 0, 0.245]), x
            )
        else:
            q = invariant(L)[0]
        r = q - h
        F = {k: factors(x, y, w)[1] for k, w, _ in vertices(s)}

        def obj(C):
            from audit import solution

            g = r + d(s, U)
            best = max(g + C * np.array([F[k] for k in s]))
            for host_idx, k, H, c in families[s]:
                host = g[host_idx] + C * F[s[host_idx]]
                sol = (
                    g[k]
                    - H / (R * U)
                    + C * (F[s[k] + s[host_idx]] - (1 - c) * F[s[host_idx]]) / c
                )
                best = max(best, solution(host, sol, c))
            if s == "LKC":
                best = max(best, drive(s, r, U)["LC"] + C * F["LC"])
            return best

        rec["invariant_M"] = brentq(obj, 0, 1e5) if obj(0) < 0 else 0
        assert rec["invariant_M"] >= M - 1e-8
        ceilings = []
        for k in range(3):
            ss = s.replace(s[k], "")

            def floor(u):
                v = np.array([u, 1 - u])
                return (
                    v
                    @ (MODELS[model](ss, "F", v, U) / (R * U) - np.delete(r, k))
                    / rel_entr(v, np.delete(x, k)).sum()
                )

            ceilings.extend([floor(u) for u in [0.25, 0.5, 0.6, 0.75]])
        rec["floor_max"] = min(ceilings)
    else:
        both = max(abs(DB.loc[k, model + "_error_K"]) for k in [i, j]) < 10
        assert not both or max_gain > 0
        rec["both_pass"] = both
    return rec


def scan(s, x, t, model):
    law = MODELS[model]
    a = "Cl" if s == "NR" else "F"
    root = np.sqrt(x)
    B = root[:, None] * np.linalg.qr(root[:, None], mode="complete")[0][:, 1:]
    return 1 + np.linalg.eigvalsh(B.T @ law.state(s, a, x, t).h @ B) / (R * t)


def check(i):
    a = DATA[i]
    s, x, t = a.s, np.array(a.x), a.t
    err = DB.loc[i, "study38_error_K"]

    def f(T):
        return max(drive(s, p(s, x, T), T).values())

    assert abs(f(t + err)) < 1e-9
    delta = max(abs(p(s, x, t) - MODELS["study38"](s, a.a, x, t) / (R * t)))
    assert delta < 1e-10
    Ts = np.linspace(min(t - 10, t + err) - 0.1, max(t + 10, t + err) + 0.1, 21)
    vals = [f(T) for T in Ts]
    assert max(np.diff(vals)) < 0
    return dict(
        id=i,
        p_delta=delta,
        curv_min=min(scan(s, x, T, "study38")[0] for T in Ts),
        drive_max_slope=max(np.diff(vals) / np.diff(Ts)),
    )


def run():
    records = []
    stats = []
    checks = []
    for group, ids in GROUPS.items():
        checks.extend(check(i) for i in ids)
        for model in ("study38", "SP"):
            trials = [
                pair(i, j, model, group)
                for i, j in permutations(ids, 2)
                if DATA[j].t - DATA[i].t > 20
            ]
            records += trials
            if group != "Kang":
                k = 14 if group.startswith("8") else 15
                records.extend(
                    pair(k, j, model, group, True)
                    for j in ids
                    if DATA[j].t > DATA[k].t + 10
                )
            r = max(trials, key=lambda r: r["M"])
            i, j = r["i"], r["j"]
            x, y = np.array(DATA[i].x), np.array(DATA[j].x)
            vals = np.array(
                [
                    scan(DATA[i].s, x + u * (y - x), DATA[j].t - 10, model)
                    for u in np.linspace(0, 1, 101)
                ]
            )
            err = DB.loc[ids, model + "_error_K"].abs()
            stats.append(
                dict(
                    group=group,
                    model=model,
                    n=len(ids),
                    rms=np.sqrt(np.mean(err**2)),
                    peak=max(err),
                    passed=sum(err < 10),
                    pairs=len(trials),
                    excluded=sum(trial["margin_R"] <= 0 for trial in trials),
                    both_pass=sum(trial["both_pass"] for trial in trials),
                    i=i,
                    j=j,
                    M=r["M"],
                    M5=max(v["M5"] for v in trials),
                    M10=max(v["M10"] for v in trials),
                    path_min=vals.min(),
                    path_max=vals.max(),
                )
            )
    df = pd.DataFrame(records)
    df.to_csv(OUT / "pairs.csv", index=False)
    checkdf = pd.DataFrame(checks)
    assert checkdf.curv_min.min() > 0
    checkdf.to_csv(OUT / "drive_checks.csv", index=False)
    pd.DataFrame(stats).to_csv(OUT / "transfer.csv", index=False)
    print(pd.DataFrame(stats).round(3).to_string(index=False))
    sub = df[df.anchor]
    peak = sub.loc[sub.groupby(["group", "model"]).invariant_M.idxmax()]
    print(peak.round(3).to_string(index=False))
    peak.to_csv(OUT / "invariants.csv", index=False)


if __name__ == "__main__":
    run()
