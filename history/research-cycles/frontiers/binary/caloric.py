"""Fixed constant integral heating law imposed on top of a contact construction."""

from edge_contact import (
    contact,
    c,
    R,
    OUT,
    HERE,
    np,
    pd,
    EUT,
    BINARY,
    FEEDS,
    brentq,
    drive,
    CONTACT,
)
from count_law import State, edge, usable
from link_law import pair, invert_pair
from nr_check import extract, prior
from edge_screen import input_for, stats
from functools import lru_cache
from multiprocessing import Pool
from dataclasses import dataclass


def heat(s, a, x):
    coeff = c.decompose.__globals__["empirical"](s, a)[0]
    p, d, h = c.decompose.__globals__["poly"](coeff, x)
    z = x * (1 - x)
    w = 1 - 2 * x
    return State(z * p, w * p + z * d, -2 * p + 2 * w * d + z * h, z * p, 0.0)


@lru_cache(100000)
def terms(r, key, x):
    if key[0] == "p":
        g = pair(r, key[1], "S", x, r.T)
    else:
        g = edge(r, key[1], "S", x, r.T)
    return g, heat(r.s, r.a, x)


def state(r, key, x, t):
    g, h = terms(r, key, x)
    u = t / r.T
    return State(
        *[
            u * v + (1 - u) * w
            for v, w in zip((g.g, g.grad, g.hess), (h.g, h.grad, h.hess))
        ],
        h.g,
        0.0,
    )


def point(r, key, x):
    g, h = terms(r, key, x)
    q = (g.mu(x) - h.mu(x)) / (R * r.T) + np.log([x, 1 - x])
    psi = h.mu(x) / R
    f = lambda t: drive(r.s, r.a, q + psi / t, t)
    if f(400)[0] <= 0 or f(1550)[0] >= 0:
        return np.nan, "none", np.nan
    t = brentq(lambda t: f(t)[0], 400.0, 1550.0)
    z = state(r, key, x, t)
    return t, f(t)[1], 1 + x * (1 - x) * z.hess / (R * t)


def can(r, k):
    if k[0] == "p":
        return r.i in EUT and invert_pair(r, k[1])[-1]
    return usable(r, k[1])


def keys():
    return [("p", d) for d in [0, 1, 2, 4, 6]] + [("g", n) for n in [0, 3, 4, 6]]


def label(k):
    return (
        ("pair" if k[0] == "p" else "group" if k[1] else "cubic")
        + (str(k[1]) if k != ("g", 0) else "")
        + "_C"
    )


def nr():
    f = extract()
    data = pd.concat(
        [f[f.role.isin(["upper", "near", "contact", "extra"])], prior()],
        ignore_index=True,
    )
    rows = []
    stats0 = []
    stress = []
    for T, xi, name in [
        (940.15, 0.328, "Holm"),
        (948.15, 0.27, "ORNL"),
        (917.15, 0.33, "early"),
    ]:
        r = contact(507, T - 940.15, xi - 0.328)
        for k in keys():
            if not can(r, k):
                continue
            e = invert_pair(r, k[1])[0] if k[0] == "p" else r.x
            for z in data.itertuples():
                temp, phase, gam = point(r, k, z.x)
                rows.append(
                    dict(
                        model=label(k),
                        source=name,
                        id=z.id,
                        role=z.role,
                        x=z.x,
                        obs=z.observed,
                        pred=temp,
                        error=temp - z.observed,
                        relative=gam,
                        phase=phase,
                        predicted_x=e,
                        dx=e - r.x,
                        input_T=T,
                    )
                )
            for dt in [-10.0, -5.0, 0.0, 5.0, 10.0]:
                a = contact(507, T - 940.15 + dt, xi - 0.328)
                if not can(a, k):
                    continue
                for role in ["Holm", "upper"]:
                    sub = data[data.role == role]
                    err = np.array(
                        [point(a, k, z.x)[0] - z.observed for z in sub.itertuples()]
                    )
                    stress.append(
                        dict(
                            model=label(k),
                            source=name,
                            group=role,
                            T=a.T,
                            dt=dt,
                            peak=max(abs(err)),
                            rms=np.mean(err**2) ** 0.5,
                            below10=sum(abs(err) < 10),
                        )
                    )
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "nr_heat.csv", index=False)
    pd.DataFrame(stress).to_csv(OUT / "nr_stress.csv", index=False)
    for (k, h), v in d.groupby(["model", "source"]):
        for gr in ["Holm", "upper", "pooled", "near", "expanded"]:
            subset = {
                "Holm": ["Holm"],
                "upper": ["upper"],
                "pooled": ["upper", "Holm"],
                "near": ["upper", "near"],
                "expanded": ["Holm", "upper", "near", "extra", "contact"],
            }[gr]
            q = v[v.role.isin(subset)]
            a = abs(q.error)
            stats0.append(
                dict(
                    model=k,
                    source=h,
                    group=gr,
                    n=len(a),
                    rms=np.mean(a * a) ** 0.5,
                    peak=max(a),
                    below10=sum(a < 10),
                    dx=q.dx.iloc[0],
                )
            )
    f = pd.DataFrame(stats0)
    f.to_csv(OUT / "nr_heat_scores.csv", index=False)
    print(
        f[(f.source == "ORNL") & (f.group.isin(["Holm", "upper"]))]
        .round(4)
        .to_string(index=False)
    )


def global_test():
    rows = []
    from link_test import basin

    for k in keys():
        for i in BINARY:
            j = input_for(i)
            if j is None or j in [4, 5] or i in FEEDS:
                continue
            r = contact(j)
            x = c.DATA[i].x[0]
            if not can(r, k):
                continue
            t, p, gam = point(r, k, x)
            rows.append(
                dict(
                    model=label(k),
                    id=i,
                    contact=j,
                    system=r.key,
                    T=t,
                    error=t - c.DATA[i].t,
                    gam=gam,
                    phase=p,
                )
            )
        for i, j, x, observed, w in basin():
            r = contact(j)
            t, p, gam = point(r, k, x)
            rows.append(
                dict(
                    model=label(k),
                    id="B" + str(i),
                    contact=j,
                    system=r.key,
                    T=t,
                    error=t - observed,
                    gam=gam,
                    phase=p,
                )
            )
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "heat_forecasts.csv", index=False)
    print("unbracketed", len(f[f["T"].isna()]))
    v = f[f.id.apply(lambda s: isinstance(s, int))]
    scores = []
    baseline = c.errors(OUT.parent / "transfer" / "bridge")
    for panel, ids in [
        ("eutectic", sorted(set(v[v.contact.isin(EUT)].id))),
        ("all", sorted(set(v.id))),
    ]:
        for k, s in v.groupby("model"):
            e = {i: a for i, a in zip(s.id, s.error) if i in ids}
            if len(e) == len(ids) and all(np.isfinite(list(e.values()))):
                scores.append(stats(e, k, baseline["study38"], panel))
        for k in ["study38", "SP"]:
            scores.append(
                stats({i: baseline[k][i] for i in ids}, k, baseline["study38"], panel)
            )
    a = pd.DataFrame(scores)
    a.to_csv(OUT / "heat_scores.csv", index=False)
    print(
        a[["panel", "model", "n", "rms_K", "peak_K", "below10", "above40"]]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    nr()
    global_test()
