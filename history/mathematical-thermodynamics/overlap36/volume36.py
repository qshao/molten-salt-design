"""Activated internal modes sharing samples from the same coordination volume."""

from itertools import combinations, product
from dataclasses import dataclass
from functools import lru_cache
import multiprocessing as mp
import os
import numpy as np
from scipy.optimize import brentq
from ladder35 import save, R, ANIONS
from fullbound36 import ORDER
from audit36 import DATA, LAWS, MASKS
from cluster_checks36 import M, GROUPS, folds, MODES, choose, data
from ten36 import stats, COLUMNS
from cage36 import tangent
from compatible36 import potential
from rubidium36 import mixed, drives, polar, state_args
from orientation36 import center
from third36 import vapor
from multi36 import P, W
from events36 import TAGS, tie, locate


@dataclass(frozen=True)
class Volume:
    n: int = 6
    rule: str = "off"
    slots: int = 1
    share: int = 1

    @property
    def key(self):
        return f"{self.rule}_{self.n}_{self.slots}_{self.share}"

    def __call__(self, s, a, x, t):
        return LAWS["C1"](s, a, x, t) + R * t * shift(self, s, a, x)[0]


def catalog():
    yield Volume()
    for n, rule, slots in product(
        (6, 12, 18, 24),
        (
            "flat",
            "nearest",
            "summed",
            "long",
            "short",
            "open",
            "field",
            "relative",
            "interchange",
        ),
        (1, 6),
    ):
        for share in dict.fromkeys([1, 2, 3, 6, n]):
            yield Volume(n, rule, slots, share)


LIB = list(catalog())


@lru_cache(None)
def access(s, a, r=0.0):
    d, k, b, A, p, tm, h = polar(s, a, r)
    t = R * 0.5 * (tm[:, None] + tm[None, :])
    E = A / t
    B = 6 * p / (1 - 0.5 * (b[:, None] + b[None, :]))
    F = B / t
    out = []
    for i, j, lng in combinations(np.argsort(d), 3):
        trip = [i, j, lng]
        Z = E[i, j], E[j, lng], E[i, lng]
        z = F[i, j], F[j, lng], F[i, lng]
        values = dict(
            flat=1.0,
            nearest=np.exp(-min(Z)),
            summed=sum(np.exp(-np.array(Z))),
            long=np.exp(-Z[1]),
            short=np.exp(-Z[0]),
            open=np.exp(-min(Z) - max(0.0, z[2] - Z[2])),
            field=np.exp(-min(z)),
            relative=1 / (1 + min(Z)),
            interchange=np.exp(-min(Z) * 6.0),
        )
        out.append(([int(c in trip) for c in range(len(s))], values))
    return out


@lru_cache(20000)
def params(law, s, a, r=0.0):
    forms = access(s, a, r)
    J = np.array([e for e, _ in forms], float).reshape(-1, len(s))
    w = np.array([v.get(law.rule, 0.0) * law.slots for _, v in forms])
    return J, w


def shift(law, s, a, x, r=0.0):
    x = np.asarray(x)
    if len(s) < 3 or law.rule == "off":
        return x * 0.0, 0.0, np.zeros((len(s), len(s)))
    J, w = params(law, s, a, r)
    n = law.n
    # Stable even as an active mole fraction tends to zero.
    p = -np.expm1(-n * x)
    y = w * np.prod(np.where(J, p, 1.0), axis=1)
    z = 1 + y.sum()
    u = J * (n * np.exp(-n * x) / p)
    L = y @ u / z
    H = (u.T * y) @ u / z
    np.fill_diagonal(H, -n * L)
    g = -np.log(z) / law.share
    grad = -L / law.share
    return grad + g - x @ grad, g, (np.outer(L, L) - H) / law.share


def base(s, a, x, t, r=0.0):
    from dataclasses import replace

    law = replace(LAWS["C1"], shift=r)
    d, k, eta, w, args, chi = state_args(s, a, "S", r)
    v = k * (d - x @ (k * d) / (x @ k))
    return (
        w
        + sum(center(t, *z, False) for z in args)
        - eta * np.outer(v, v) / (x @ k)
        + potential(law, s, a, x, True)[2]
    ) / (R * t) + chi


def stability(law, s, a, x, t, r=0.0):
    D = tangent(x)
    return (
        1
        + np.linalg.eigvalsh(
            D.T @ (base(s, a, x, t, r) + shift(law, s, a, x, r)[2]) @ D
        )[0]
    )


def phase(law, s, a, x, r=0.0):
    from dataclasses import replace

    parent = replace(LAWS["C1"], shift=r)
    adj = potential(parent, s, a, x)[0]
    ent = shift(law, s, a, x, r)[0]

    def f(t):
        mu = mixed(s, a, x, t, "S", r, full=False)[0] + adj + R * t * ent
        return max((v, k) for k, v in drives(s, a, mu, t).items())

    if f(260.0)[0] < 0 or f(1550.0)[0] > 0:
        return np.nan, "no_root"
    t = brentq(lambda z: f(z)[0], 260.0, 1550.0, xtol=1e-7)
    return t, f(t)[1]


def cases():
    for n in (3, 4, 5):
        for seq in combinations(ORDER, n):
            s = "".join(seq)
            parts = [np.full(n, 1.0 / n)]
            for j in (5, 10) if n == 3 else (6,):
                parts.extend(
                    [np.diff([0, *y, j]) / j for y in combinations(range(1, j), n - 1)]
                )
            for u in (0.008, 0.04):
                for i in range(n):
                    x = np.full(n, u)
                    x[i] = 1 - u * (n - 1)
                    parts.append(x)
                    y = np.full(n, (1 - u) / (n - 1))
                    y[i] = u
                    parts.append(y)
            for a in ANIONS:
                for x in parts:
                    yield s, a, x
    for i in np.where(M)[0]:
        q = DATA[i]
        yield q.s, q.a, np.asarray(q.x)


def screening():
    candidates = []
    for s, a, x in cases():
        D = tangent(x)
        grid = [450.0, 650.0, 850.0, 1150.0, 1500.0]
        B = [np.eye(len(s) - 1) + D.T @ base(s, a, x, t) @ D for t in grid]
        candidates.append((s, a, x, D, np.array(B), grid))
    return candidates


@lru_cache(None)
def coef(s, a, n):
    terms = [params(law, s, a) for law in LIB if law.n == n]
    return terms[0][0], np.array([q[1] for q in terms])


def check(q):
    s, a, x, D, B, t = q
    minima = np.zeros((len(LIB), len(t)))
    for n in (6, 12, 18, 24):
        idx = np.where(np.array([law.n for law in LIB]) == n)[0]
        J, w = coef(s, a, n)
        p = -np.expm1(-n * x)
        y = w * np.prod(np.where(J, p, 1.0), axis=1)
        z = 1 + y.sum(1)
        loggrad = J * (n * np.exp(-n * x) / p)
        g = (y @ loggrad) / z[:, None]
        H = (loggrad.T[None, :, :] * y[:, None, :]) @ loggrad / z[:, None, None]
        j = np.arange(len(s))
        H[:, j, j] = -n * g
        dd = (g[:, :, None] * g[:, None, :] - H) / np.array(
            [LIB[k].share for k in idx]
        )[:, None, None]
        combined = B[None, :, :, :] + (D.T @ dd @ D)[:, None, :, :]
        minima[idx] = np.linalg.eigvalsh(combined)[..., 0]
    return minima


def evaluate(m):
    law = LIB[m]
    rows = []
    for i in np.where(M | MASKS["section_printed"])[0]:
        q = DATA[i]
        x = np.asarray(q.x)
        t, k = phase(law, q.s, q.a, x)
        ok = stability(law, q.s, q.a, x, t) if np.isfinite(t) else np.nan
        rows.append([law.key, i, q.id, q.tag, q.t, t, t - q.t, k, ok])
    return m, rows, vapor(law)


def main():
    cases = screening()
    minima = np.full(len(LIB), np.inf)
    which = np.zeros(len(LIB), int)
    at = np.zeros(len(LIB))
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        for j, z in enumerate(pool.imap(check, cases, chunksize=8)):
            low = z.min(1)
            hit = low < minima
            minima[hit] = low[hit]
            which[hit] = j
            at[hit] = np.asarray(cases[j][-1])[z.argmin(1)[hit]]
        guards = []
        for i, law in enumerate(LIB):
            s, a, x = cases[which[i]][:3]
            guards.append(
                [
                    law.key,
                    len(cases) * len(cases[0][-1]),
                    minima[i],
                    s,
                    a,
                    at[i],
                    "/".join(map(str, x)),
                ]
            )
        save("volume_guard", "law cases low s a T x", guards)
        print("laws passing grid", sum(minima > 0), flush=True)
        res = pool.map(evaluate, np.where(minima > 0)[0], chunksize=1)
    points, summary, names, errors = [], [], [], []
    reference = data()[0]
    for j, rows, pressure in res:
        name = LIB[j].key
        points.extend(rows)
        v = reference.copy()
        for rec in rows:
            v[rec[1]] = rec[6]
        valid = all(np.isfinite(q[-1]) and q[-1] > 0 for q in rows)
        for key, mask in GROUPS.items():
            summary.append(
                [
                    name,
                    int(valid),
                    pressure,
                    int(abs(pressure - P) <= W),
                    key,
                    *stats(v, mask),
                ]
            )
        if valid:
            names.append(name)
            errors.append(v)
    save("volume_points", "law id key tag target T error solid curvature", points)
    save("volume_summary", "law valid pressure insideP group " + COLUMNS, summary)
    choose_sets(np.array(errors), names)


def choose_sets(e, names):
    rows = []
    calls = []
    selected = {0}
    for key in ("triple", "transfer", "section_S5", "larger", "non_Rb"):
        for mode in MODES:
            j = choose(e, GROUPS[key], mode)
            selected.add(j)
            for k, mask in GROUPS.items():
                rows.append([key, mode, names[j], k, *stats(e[j], mask)])
    cv = []
    for mode in MODES:
        for typ, k, test in folds():
            j = choose(e, M & ~test, mode)
            for i in np.where(M & test)[0]:
                calls.append([mode, typ, k, i, names[j], e[j, i]])
            cv.append(
                [mode, typ, k, names[j], (M & ~test).sum(), *stats(e[j], M & test)]
            )
    totals = []
    for mode in MODES:
        for typ in ("system", "cation", "anion"):
            v = np.full(len(DATA), np.nan)
            for md, om, k, i, name, r in calls:
                if md == mode and om == typ:
                    if not np.isfinite(v[i]) or abs(r) > abs(v[i]):
                        v[i] = r
            assert np.isfinite(v[M]).all()
            for k in ("larger", "transfer", "section_S5"):
                totals.append([mode, typ, k, *stats(v, GROUPS[k])])
    save("volume_transfer", "mode omit group " + COLUMNS, totals)
    save("volume_select", "train mode law group " + COLUMNS, rows)
    save("volume_held", "mode omit key law train_n " + COLUMNS, cv)
    save("volume_predictions", "mode omit key id law error", calls)
    contacts = []
    for j in sorted(selected):
        law = next(v for v in LIB if v.key == names[j])
        for spec in TAGS:
            a, s, br, st, src = spec
            status, q = tie(spec, law)
            row = [law.key, s, a, br, st, src, status]
            if q is None:
                contacts.append(row + [""] * 8)
                continue
            x, t, _, phi, typ, err, other = q
            y, tr, w = locate(src) if src else (np.full_like(x, np.nan), np.nan, "")
            contacts.append(
                row
                + [
                    typ,
                    w,
                    t,
                    t - tr,
                    np.max(abs(x - y)),
                    phi.min(),
                    err,
                    "/".join(map(str, x)),
                ]
            )
    save(
        "volume_ties",
        "law s a branch phases source status type observed T error dx lever other x",
        contacts,
    )


if __name__ == "__main__":
    main()
