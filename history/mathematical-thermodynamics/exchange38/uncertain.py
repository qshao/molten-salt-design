"""Average Gibbs corrections over the discrete routes in descriptor stress tests."""

from collections import defaultdict
from core import (
    OUT,
    SYS,
    base_H,
    tangent,
    read,
    DATA,
    IDS,
    BIG,
    R,
    LAWS,
    triads,
    correction,
    stats,
    save,
    upper,
    TAGS,
    tie,
    locate,
)
import numpy as np
from guard import grid


def run():
    weights = defaultdict(dict)
    for r in read(OUT / "choice_sensitivity.csv"):
        weights[r["s"], r["a"]][r["decision"]] = int(r["n"]) / 512
    assert all(sum(q.values()) == 1 for q in weights.values())

    def model(s, a, x, t):
        mu = LAWS["V12"](s, a, x, t)
        for _, z in triads(s, a):
            for k, w in weights[z, a].items():
                mu = mu + w * R * t * correction(s, a, x, {(z, a): k})[0]
        return mu

    checks = []
    for s, a in SYS:
        xs = grid(s, a)
        curvatures = []
        for x in xs:
            h = sum(
                w * correction(s, a, x, {(z, a): k})[2]
                for _, z in triads(s, a)
                for k, w in weights[z, a].items()
            )
            D = tangent(x)
            for t in [450, 600, 750, 900, 1200, 1500]:
                curvatures.append(
                    1 + np.linalg.eigvalsh(D.T @ (base_H(s, a, x, t, "V12") + h) @ D)[0]
                )
        checks.append(dict(s=s, a=a, n=len(curvatures), low=min(curvatures)))
    save("averaged_guard", checks)
    err = {}
    rows = []
    for i in IDS:
        q = DATA[i]
        t, first = upper(model, q.s, q.a, np.array(q.x))
        err[i] = t - q.t
        rows.append(dict(id=i, s=q.s, a=q.a, T=t, first=first, error=err[i]))
    save("averaged_points", rows)
    save(
        "averaged_scores",
        [
            dict(label=k, **stats(ids, err))
            for k, ids in [("all", IDS), ("larger", BIG)]
        ],
    )
    rows = []
    for sp in TAGS:
        if not sp[-1]:
            continue
        status, q = tie(sp, model)
        x, t, kind = locate(sp[-1])
        rows.append(
            dict(
                source=sp[-1],
                status=status,
                kind=q[4],
                error=q[1] - t,
                dx=100 * max(abs(x - q[0])),
                lever=min(q[3]),
            )
        )
    save("averaged_events", rows)


if __name__ == "__main__":
    run()
