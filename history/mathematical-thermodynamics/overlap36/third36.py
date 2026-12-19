"""Face-preserving third-species hypotheses conditional on the binary liquid.

Terms represent independent or signed changes in repeated-contact work.
The nominal ordered weight is x_i x_j x_k, times the probability of
the extra site. No measured liquid coefficients are inferred.
"""

from dataclasses import dataclass
import os
import multiprocessing as mp
from functools import lru_cache
from itertools import combinations, product
import numpy as np
from ladder35 import R, CODE, ANIONS, save
from cage36 import inputs, tangent, base
from gates36 import scales
from multi36 import pixels, host, U10, U, T, pure_pressure, P
from events36 import TAGS, locate, tie
from experiment36 import SAMPLES
from solids36 import point, metrics
from sensitivity36 import SOFT_LAWS

S = SOFT_LAWS[0]
TRIPLES = ["".join(j) for j in combinations(CODE, 3)]


@dataclass(frozen=True)
class Three:
    gate: str = "off"
    work: str = "work"
    mult: float = 1.0
    core: object = S

    @property
    def key(self):
        return f"{self.gate}_{self.work}_{self.mult:g}"

    def __call__(self, s, a, x, t):
        mu = self.core(s, a, x, t)
        if len(s) <= 2 or self.gate == "off":
            return mu
        return mu + response(self, s, a, np.asarray(x))[0]


def shape(wu, wi, rule):
    # Impose relative signs in ordered short, intermediate, long contact order.
    return {
        "zero": (0, 0, 0),
        "flat": (-wi, -wi, -wi),
        "penalty": (wu, wu, wu),
        "tiny": (-wi, 0, 0),
        "mid": (0, -wi, 0),
        "big": (0, 0, -wi),
        "short": (-wi, wu, wu),
        "bridge": (wu, -wi, wu),
        "long": (wu, wu, -wi),
        "split": (-wi, wu, -wi),
        "odd": (-wi, 0, wu),
        "inv": (wu, 0, -wi),
    }[rule]


def scenario(A, B, p, t, h, gate):
    # Work and induction evaluated on the two most dissimilar species
    # in this triple. Distances determine the notion of short and long.
    heat = R * t
    rule = {
        "balance": "bridge" if B > A else "split",
        "reverse": "short" if B > A else "long",
        "dominant": "short" if B - A > heat else "bridge",
        "ends": "split" if A > B else "bridge" if B - A < heat else "short",
        "size": "short" if B > A else "split",
        "selective": "zero" if p < heat else "short" if B - A > heat else "bridge",
        "weak": "flat" if p < heat else "short" if B - A > heat else "bridge",
        "barrier": "flat" if A < h else "short" if B - A > heat else "bridge",
        "middle": "split" if B < A else "mid",
    }.get(gate, gate)
    return rule


@lru_cache(32768)
def matrices(law, s, a):
    d = inputs(s, a)[0]
    A, B, p, t, _, h = scales(s, a, law.core.core)
    Q = []
    G = []
    for idx in combinations(np.argsort(d), 3):
        i, j, k = idx
        u, v = A[i, k], B[i, k]
        split = scenario(u, v, p[i, k], t[i, k], h[i, k], law.gate)
        wa, wb = {
            "work": (u, u),
            "field": (v, v),
            "both": (u, v),
            "contrast": (abs(u - A[i, j] - A[j, k]), abs(v - B[i, j] - B[j, k])),
        }[law.work]
        z = np.zeros(len(s))
        z[list(idx)] = shape(wa, wb, split)
        Q.append([float(m in idx) for m in range(len(s))])
        G.append(z * law.mult)
    return np.array(Q), np.array(G)


def response(law, s, a, x, second=False):
    Q, G = matrices(law, s, a)
    u = Q / x
    h = np.exp(Q @ np.log(x))
    bracket = G @ x
    e = h @ bracket
    f = (h * bracket) @ u + h @ G
    mu = f - 3 * e
    if not second:
        return mu, e
    cross = (h[:, None] * G).T @ u
    K = (
        u.T @ ((h * bracket)[:, None] * u)
        - np.diag((h * bracket) @ (u / x))
        + cross
        + cross.T
    )
    return mu, e, K


GATES = (
    "flat",
    "penalty",
    "tiny",
    "mid",
    "big",
    "short",
    "bridge",
    "long",
    "split",
    "odd",
    "inv",
    "balance",
    "reverse",
    "dominant",
    "ends",
    "size",
    "selective",
    "weak",
    "barrier",
    "middle",
)
LAWS = [Three()] + [
    Three(*q)
    for q in product(
        GATES, ("work", "field", "both", "contrast"), (1 / 6, 1 / 3, 1 / 2, 1, 2, 3, 6)
    )
]
LOOKUP = {q.key: q for q in LAWS}


def signature(law):
    if law.gate == "off":
        return (0.0,) * 24
    return tuple(
        np.round(np.concatenate([matrices(law, CODE, a)[1].ravel() for a in ANIONS]), 7)
    )


def unique():
    found = {}
    rows = []
    for i, q in enumerate(LAWS):
        key = signature(q)
        j = found.setdefault(key, i)
        rows.append([i, q.key, j, LAWS[j].key])
    save("third_names", "index law representative label", rows)
    return list(found.values())


def structure(st, law):
    item = []
    for s, a in product(TRIPLES, ANIONS):
        q = np.zeros(3) if law.gate == "off" else matrices(law, s, a)[1][0]
        item.append([st, law.key, s, a, *q])
    return item


def observations():
    for q in SAMPLES[12:20]:
        yield (
            q.s,
            q.a,
            "primary" if len(q.s) == 3 else "four",
            q.source,
            np.array(q.x),
            q.t,
        )
    for a, s, k, b, src in TAGS:
        if src:
            x, t, _ = locate(src)
            yield s, a, "fixed", src, x, t
    for p, s, case, event, u, lo, hi, t, tlo, thi, *w in pixels():
        if event != "upper" or case not in ("printed", "S5"):
            continue
        group = case if s == "LNC" else "both"
        yield s, "F", group, p, np.array(w[:3]), t
    yield CODE, "F", "four", "INL", host(U10), 726.05


OBS = list(observations())


@lru_cache(None)
def backbone(s, a, t, order):
    # Hessian of leading Gibbs energy / RT, projected on unconstrained axes.
    k, u, c, B = base(s, a, S.core)
    d = inputs(s, a)[0]
    eta = 1 / S.z
    F = S.response(s, a, t, False)
    xx = np.array(
        [
            np.diff([0, *steps, order]) / order
            for steps in combinations(range(1, order), len(s) - 1)
        ]
    )
    num = xx @ (k * d)
    q = xx @ k
    g = (d - num[:, None] / q[:, None]) * k
    W = (u - B + F)[None, :, :] - eta * g[:, :, None] * g[:, None, :] / q[:, None, None]
    D = np.stack([tangent(x) for x in xx])
    return xx, D, W


def inspect(law, s, a, t, order):
    xx, D, W = backbone(s, a, t, order)
    if law.gate == "off":
        H = W
    else:
        Q, G = matrices(law, s, a)
        v = Q[None, :, :] / xx[:, None, :]
        h = np.exp(np.log(xx) @ Q.T)
        e = h * (xx @ G.T)
        u = v.transpose(0, 2, 1)
        cross = G.T @ (h[:, :, None] * v)
        K = (
            u @ (e[:, :, None] * v)
            - np.eye(len(s)) * ((e[:, :, None] * v).sum(1) / xx)[:, :, None]
        )
        H = W + K + cross + cross.transpose(0, 2, 1)
    r = 1 + np.linalg.eigvalsh(D.transpose(0, 2, 1) @ H @ D)[:, 0] / (R * t)
    i = np.argmin(r)
    return r[i], xx[i]


def screen(law, order=12, temps=(500.0, 650.0, 800.0, 1000.0, 1250.0, 1500.0)):
    out = []
    for s, a in product([*TRIPLES, CODE], ANIONS):
        low, t, x = min(
            (r, t, x) for t in temps for r, x in [inspect(law, s, a, t, order)]
        )
        out.append(
            [law.key, s, a, low, t, *[x[s.index(c)] if c in s else 0 for c in CODE]]
        )
    return out


def vapor(law):
    m = law(CODE, "F", host(U), T)
    act = np.exp(m[-1] / (R * T))
    p, d = pure_pressure("piecewise")
    return p * act + 2 * d * act**2


def run_one(i):
    law = LAWS[i]
    checks = screen(law)
    good = min(q[3] for q in checks) > 0
    # Avoid treating an unstable candidate as an equilibrium phase prediction.
    if not good:
        return i, checks, None, None, None
    error = np.array([point(s, a, x, law)[0] - t for s, a, _, _, x, t in OBS])
    press = vapor(law)
    inv = []
    for spec in TAGS:
        a, s, br, st, src = spec
        status, q = tie(spec, law)
        info = [law.key, s, a, br, src, status]
        if q is None:
            inv.append(info + [""] * 11)
            continue
        x, t, r, phi, typ, err, other = q
        y, tr, obs = locate(src) if src else (np.full_like(x, np.nan), np.nan, "")
        inv.append(
            info
            + [
                typ,
                obs,
                t,
                t - tr,
                np.max(abs(x - y)),
                phi.min(),
                err,
                *[x[s.index(c)] if c in s else 0.0 for c in CODE],
            ]
        )
    return i, checks, error, press, inv


SYST = np.array([q[0] for q in OBS])
CLASS = np.array([q[2] for q in OBS])
GROUPS = {k: (CLASS == k) for k in ("primary", "fixed", "four")}
GROUPS.update({k: np.isin(CLASS, [k, "both"]) for k in ("S5", "printed")})


def evals(x):
    return np.column_stack((np.sqrt((x * x).mean(axis=1)), np.max(abs(x), axis=1)))


def ranked(e, ids):
    folds = []
    held = []
    selected = {0}
    for scenario, names in [
        ("observed", ["primary", "S5"]),
        ("historic", ["fixed", "S5"]),
        ("printed", ["primary", "printed"]),
        ("sections", ["S5"]),
        ("contacts", ["primary"]),
    ]:
        for scope in ["full", "simple", "decision"]:
            good = [
                i
                for i, k in enumerate(ids)
                if not i
                or scope == "full"
                or (LAWS[k].gate in GATES[:11]) == (scope == "simple")
            ]
            test = np.zeros_like(e[0])
            for block in ["full", *TRIPLES]:
                fit = SYST != block
                mat = np.column_stack(
                    [evals(e[:, GROUPS[name] & fit]) for name in names]
                )
                ratio = mat / mat[0]
                ratio[~np.isfinite(ratio)] = np.inf
                risk, avg = ratio.max(1), ratio.mean(1)
                j = min(good, key=lambda r: (risk[r], avg[r], r))
                sel = ids[j]
                selected.add(sel)
                folds.append(
                    [
                        scenario,
                        scope,
                        block,
                        sel,
                        LAWS[sel].key,
                        risk[j],
                        avg[j],
                        len(good),
                    ]
                )
                if block == "full":
                    whole = e[j]
                else:
                    test[~fit] = e[j, ~fit]
            for name, group in GROUPS.items():
                for lab, v in (("full", whole), ("triple", test)):
                    if name == "four" and lab == "triple":
                        continue
                    w = v[group]
                    bad = np.where(group)[0][np.argmax(abs(w))]
                    held.append(
                        [
                            scenario,
                            scope,
                            lab,
                            name,
                            group.sum(),
                            *metrics(w),
                            bad,
                            OBS[bad][0],
                            OBS[bad][3],
                        ]
                    )
    save("third_folds", "scenario scope omitted index law risk mean n", folds)
    save(
        "third_transfer",
        "scenario scope test group n rms peak worst system label",
        held,
    )
    return selected


def trial():
    indices = unique()
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        results = list(pool.imap(run_one, indices, chunksize=3))
    facts = []
    errors = []
    checks = []
    rx = []
    all_scores = []
    weights = []
    ids = []
    for j, guard, err, p, events in results:
        law = LAWS[j]
        checks += guard
        weights += structure(j, law)
        low = min(v[3] for v in guard)
        if err is None:
            continue
        ids.append(j)
        errors.append(err)
        for n, (s, a, tag, label, x, t) in enumerate(OBS):
            facts.append([j, law.key, n, s, a, tag, label, t, err[n] + t, err[n]])
        rx += events
        tests = [v for v in events if v[4]]
        solves = [v for v in tests if v[5] == "ok"]
        correct = [v for v in solves if v[6] == v[7]]
        o = [j, law.key, low, p, p - P, (p - P) / 0.018, len(solves), len(correct)]
        if len(solves) == len(tests):
            o.extend(
                [*metrics([v[9] for v in solves]), *metrics([v[10] for v in solves])]
            )
        else:
            o.extend([np.nan] * 4)
        all_scores.append(
            o + [c for mask in GROUPS.values() for c in metrics(err[mask])]
        )
    selected = ranked(np.stack(errors), ids)
    save("third_guards", "law system anion curv T Li Na K Cs", checks)
    save("third_matrix", "index law system anion short middle long", weights)
    save("third_points", "index law id system anion group source obs T error", facts)
    save(
        "third_ties",
        "law system anion branch source status type reported T dT dx minf spill Li Na K Cs",
        rx,
    )
    save(
        "third_scores",
        "index law curv pressure dP units viable correct invariant_rms invariant_peak dx_rms dx_peak "
        + " ".join(k + "_rms " + k + "_peak" for k in GROUPS),
        all_scores,
    )
    more = []
    for i in sorted(selected):
        more += screen(LAWS[i], 24, np.linspace(450.0, 1500.0, 22))
    save("third_dense", "law system anion curv T Li Na K Cs", more)
    print("third", len(LAWS), len(indices), len(ids), "selected", sorted(selected))


if __name__ == "__main__":
    trial()
