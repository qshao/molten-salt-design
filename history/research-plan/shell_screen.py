"""Retrospective test of the molecular reviewer's single fixed replacement."""

import csv
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, prod

import numpy as np

from review_checks import HERE, DATA, MODEL
from core import upper
from rubidium36 import state_args

Z = 6


@lru_cache(None)
def shells(s, a):
    d, k, eta, *_ = state_args(s, a, "S")
    assert eta == 1 / Z
    n = np.array(
        [
            np.bincount(list(r), minlength=len(s))
            for r in combinations_with_replacement(range(len(s)), Z)
        ]
    )
    counts = np.array(
        [factorial(Z) // prod(factorial(int(u)) for u in row) for row in n]
    )
    assert sum(counts) == len(s) ** Z
    f = n / Z
    centers = f @ (k * d) / (f @ k)
    energies = 0.5 * np.sum(f * k * (d - centers[:, None]) ** 2, axis=1)
    return n, counts, energies, eta, d, k


def shift(s, a, x, derivative=True):
    n, counts, energies, eta, d, k = shells(s, a)
    p = counts * np.prod(x**n, axis=1)
    assert abs(p.sum() - 1) < 1e-12
    mean = p @ energies
    local = 0.5 * k * (d - (x @ (k * d)) / (x @ k)) ** 2
    delta = eta * (mean - x @ local)
    assert delta < 1.0e-7
    if not derivative:
        return delta
    mu = eta * ((p * energies) @ n / x - (Z - 1) * mean - local)
    assert abs(x @ mu - delta) < 1e-8
    return mu


def screen():
    with (HERE / "records.csv").open() as f:
        records = list(csv.DictReader(f))
    checked = set()
    for r in records:
        i = int(r["id"])
        q = DATA[i]
        s, a = q.s, q.a
        b = np.array(q.x)
        if (s, a) not in checked:
            checked.add((s, a))
            for e in np.eye(len(s)):
                assert abs(shift(s, a, e, False)) < 1e-8

                def total(h):
                    return (1 + h) * shift(s, a, (b + h * e) / (1 + h), False)

                assert (
                    abs((total(1e-6) - total(-1e-6)) / 2e-6 - e @ shift(s, a, b)) < 1e-4
                )
            if len(s) > 2:
                face = b[:-1] / b[:-1].sum()
                assert (
                    abs(
                        shift(s, a, np.r_[face, 0], False)
                        - shift(s[:-1], a, face, False)
                    )
                    < 1e-8
                )
        dm = shift(s, a, b)

        def alt(ss, aa, x, t):
            assert (ss, aa) == (s, a) and np.array_equal(x, b)
            return MODEL(ss, aa, x, t) + dm

        prior, _ = upper(MODEL, s, a, b)
        new, leader = upper(alt, s, a, b)
        assert abs(prior - q.t - float(r["study38_error_K"])) < 1e-5
        yield dict(
            id=i,
            chemistry=s + "-" + a,
            n=len(s),
            old_K=prior - q.t,
            shell_K=new - q.t,
            phase=leader,
            dH_Jmol=b @ dm,
        )


def summarize(rows):
    for key in ["all", "2", "3", "4", "LR-F", "LC-Cl", "NC-F", "KR-F", "LKR-F"]:
        sub = [r for r in rows if key in ("all", str(r["n"]), r["chemistry"])]
        for model in ("old_K", "shell_K"):
            e = np.array([r[model] for r in sub])
            by = {}
            for r in sub:
                by.setdefault(r["chemistry"], []).append(r[model])
            yield dict(
                panel=key,
                model=model,
                n=len(sub),
                rms=np.mean(e**2) ** 0.5,
                system_rms=np.mean([np.mean(np.square(v)) for v in by.values()]) ** 0.5,
                peak=abs(e).max(),
                peak_id=sub[abs(e).argmax()]["id"],
                pass10=int(sum(abs(e) < 10)),
                above40=int(sum(abs(e) > 40)),
                pass_systems=sum(max(map(abs, v)) < 10 for v in by.values()),
            )


if __name__ == "__main__":
    rows = list(screen())
    assert len(rows) == 391
    for fn, table in [
        ("shell_screen.csv", rows),
        ("shell_summary.csv", list(summarize(rows))),
    ]:
        with (HERE / fn).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=table[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
