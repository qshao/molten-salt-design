"""Retrospective tests of when to transport one measured invariant temperature."""

from project import (
    EUT,
    c,
    OUT,
    pd,
    np,
    contact,
    parent,
    invert,
    choices,
    feeds,
    stats,
    R,
    label,
)
from itertools import product
from collections import Counter
from functools import lru_cache
from edge_screen import input_for
from hold import rank, ids


def descriptor(r, b, k):
    inv = invert(r, b, k)
    if not inv["valid"]:
        return dict(valid=False)
    p = parent(r, b, r.x, r.T)
    mu = r.gamma - p.mu(r.x) / (R * r.T)
    sides = sum(len(z) == 1 for z in r.names)
    return dict(
        valid=True,
        pure=sides,
        compound=r.i in (2, 8, 505, 509),
        delta=inv["delta"],
        A=inv["variable"],
        d1=mu[0],
        d2=mu[1],
        same=mu[0] * mu[1] >= 0,
        positive=min(mu) >= 0,
        negative=max(mu) <= 0,
    )


def rules(z):
    if not z["valid"]:
        return set()
    u = {"all"}
    if not z["compound"]:
        u.add("simple")
        if z["pure"]:
            u.add("one_pure")
        if z["pure"] == 2:
            u.add("two_pure")
    if z["same"]:
        u.add("sign")
        if z["positive"]:
            u.add("both_up")
        if z["negative"]:
            u.add("both_down")
    for tol in [0.005, 0.01, 0.02]:
        if abs(z["delta"]) <= tol:
            u.add(f"dx{tol}")
    return u


def count(base, rule):
    # Max five retained binary choices or six SP coefficients.
    # Contact U, basis, transfer type. One diagnostic rule for a filtered model.
    return (
        dict(mol=5, cal=3, sp=6)[base]
        + 3
        + (rule != "all")
        + int(rule.startswith("dx") or rule in ("sign", "both_up", "both_down"))
    )


def catalog():
    proj = pd.read_csv(OUT / "projection.csv")
    proj = proj[proj.group == "eut"]
    desc = []
    options = {}
    for b, k, t in choices():
        policy = {}
        for j in sorted(EUT):
            r = contact(j)
            z = descriptor(r, b, k)
            for v in rules(z):
                policy.setdefault(v, []).append(j)
            if t == "S":
                desc.append(dict(system=r.key, j=j, parent=b, basis=k, **z))
        key = label((b, k, t))
        f = proj[proj.model == key]
        for v, keys in sorted(policy.items()):
            a = f[f.contact.isin(keys)]
            assert a.error.notna().all()
            options[key + "_" + v] = (count(b, v), keys, dict(zip(a.id, a.error)))
    pd.DataFrame(desc).to_csv(OUT / "descriptors.csv", index=False)
    return options


def switch():
    base = c.errors(OUT.parent / "transfer" / "bridge")
    ref = base["study38"]
    opts = catalog()
    ident = np.array([i for i, j, *_ in feeds()])
    J = np.array([input_for(i) for i in ident])
    original = ref
    hints = c.groups("source")
    prov = c.groups("provenance")
    pools = {
        "all": ident,
        "other_hint": np.array([i for i, j in zip(ident, J) if hints[i] != hints[j]]),
        "other_family": np.array([i for i, j in zip(ident, J) if prov[i] != prov[j]]),
    }
    entries = {"study38": (5, [], {}), "SP": (6, list(sorted(EUT)), base["SP"]), **opts}
    measures = []
    for k, (n, jj, d) in entries.items():
        for selection, sub in pools.items():
            for where in ["combined", "native"]:
                if where == "native" and k in base:
                    continue
                rows = [i for i in sub if i in d or where != "native"]
                if not rows:
                    continue
                err = {i: d.get(i, ref[i]) for i in rows}
                measures.append(
                    dict(
                        n_entries=n,
                        contacts=" ".join(map(str, jj)),
                        where=where,
                        n_changed=sum(i in d for i in rows),
                        **stats(err, k, original, selection),
                    )
                )
    f = pd.DataFrame(measures)
    f.to_csv(OUT / "policies.csv", index=False)
    z = f[(f.panel == "all") & (f["where"] == "combined") & (f.n_entries <= 10)]
    for w in [
        z.nsmallest(6, ["peak_K", "equal_system_rms_K"]),
        z.nsmallest(4, "equal_system_rms_K"),
        z[z.model.str.startswith("mol_rad_S_")],
    ]:
        print(
            w[
                [
                    "model",
                    "n_entries",
                    "contacts",
                    "rms_K",
                    "equal_system_rms_K",
                    "peak_K",
                    "below10",
                    "all_pass",
                    "above40",
                    "new_severe",
                ]
            ]
            .round(2)
            .to_string(index=False)
        )

    # Match hold.rank's reference ordering for its grouped statistics.
    name = ["study38"] + sorted(k for k, (n, _, _) in opts.items() if n <= 10)
    cost = np.array([entries[k][0] for k in name])

    def mat(n):
        return np.array([entries[n][2].get(i, ref[i]) for i in ids])

    err = np.array([mat(k) for k in name])
    restrict = np.isin(ids, ident)
    J = np.array([input_for(i) if input_for(i) in EUT else -1 for i in ids])
    ~np.isin(ids, sorted(EUT))
    res = []
    fold = []
    raw = []
    for axis in ["system", "source", "provenance", "halide", "cation"]:
        g = c.groups(axis) if axis != "cation" else {i: c.DATA[i].s for i in ids}
        groups = sorted(set(g[i] for i in ident)) if axis != "cation" else list(c.ORDER)
        for policy in ["conditional", "no_group_input"]:
            summary = {}
            freq = {}
            for key in groups:
                match = lambda s: key in s if axis == "cation" else s == key
                held = restrict & np.array([match(g[i]) for i in ids])
                if not held.any():
                    continue
                exclude = np.array([j >= 0 and match(g[j]) for j in J])
                train = restrict & ~held
                adjusted = err.copy()
                if policy == "no_group_input":
                    adjusted[:, exclude] = adjusted[0, exclude]
                for how, idx in rank(adjusted, train, cost).items():
                    out = dict(zip(ids[held], adjusted[idx, held]))
                    fold.append(
                        dict(
                            axis=axis,
                            key=key,
                            method=how,
                            input=policy,
                            unavailable=sum(held & exclude),
                            **stats(out, name[idx], ref, "held"),
                        )
                    )
                    freq.setdefault(how, Counter())[name[idx]] += 1
                    a = summary.setdefault(how, {})
                    for i, e in out.items():
                        if i not in a or abs(e) > abs(a[i]):
                            a[i] = e
                        raw.append(
                            dict(
                                axis=axis,
                                key=key,
                                input=policy,
                                method=how,
                                model=name[idx],
                                i=i,
                                error=e,
                            )
                        )
            for how, a in summary.items():
                assert set(a) == set(ident)
                res.append(
                    dict(
                        axis=axis,
                        input=policy,
                        method=how,
                        choices=str(dict(freq[how])),
                        **stats(a, "selector", ref, "held"),
                    )
                )
    pd.DataFrame(raw).to_csv(OUT / "policy_hold.csv", index=False)
    pd.DataFrame(fold).to_csv(OUT / "policy_folds.csv", index=False)
    y = pd.DataFrame(res)
    y.to_csv(OUT / "policy_scores.csv", index=False)
    print(
        y[y.input == "conditional"][
            [
                "axis",
                "method",
                "rms_K",
                "equal_system_rms_K",
                "peak_K",
                "below10",
                "new_severe",
                "all_pass",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    switch()
