"""Negative control. Permute only the mapping from chemistry to gates.

Use all distinct paired cation relabelings and either halide order.
Physically impossible shuffled curves are counted, with no post-fit repairs.
"""

from dataclasses import dataclass
from itertools import permutations, product
import multiprocessing as mp
import os
from functools import lru_cache

import numpy as np
from ladder35 import CODE, ANIONS, save
from smooth36 import Blend, response, store
from robust36 import LAWS, SCOPES, TASKS, assembled
from experiment36 import (
    guard,
    residuals,
    BIN,
    splits,
    risk,
    scores,
    COLUMNS,
)
from sensitivity36 import SOFT_LAWS


MAPS = list(product(map("".join, permutations(CODE)), (False, True)))


@dataclass(frozen=True)
class Permute(Blend):
    order: str = CODE
    swap: bool = False

    def response(self, s, a, t, full=True):
        return response(t, *mapped(s, a, self), full=full)


@lru_cache(8192)
def mapped(s, a, spec):
    # Always take release energies from the actual chemistry. The leading
    # multiplicities and the orientation entropy alone come from the donor.
    q = "".join(spec.order[CODE.index(c)] for c in s)
    b = ANIONS[1 - ANIONS.index(a)] if spec.swap else a
    real, _ = store(s, a, spec)
    donor, offset = store(q, b, spec)
    args = tuple(
        (target[0], source[1], source[2]) for target, source in zip(donor, real)
    )
    return args, offset


def single(arg):
    j, order, swap = arg
    law = Permute(**vars(LAWS[j]), order=order, swap=swap)
    e = residuals(law)
    check = np.array([q[4:7] for q in guard(law)])
    return e, bool((check > 0).all())


def summarize_block(e, valid, order, swap):
    state = {}
    out = []
    fm = []
    aggregate = []
    for plan, terms, scale in TASKS:
        if plan not in ("curves", "all", "tail"):
            continue
        for split, block, mask in splits():
            train = BIN if split == "full" else BIN & ~mask
            a, b = risk(e, train, terms, scale=scale)
            groups = {
                k: np.where(reg & valid)[0]
                for k, reg in SCOPES.items()
                if k in ("tight", "wide")
            }
            fixed = next(i for i, q in enumerate(LAWS) if q == SOFT_LAWS[0])
            groups["frozen_S"] = [fixed]
            for group, ids in groups.items():
                if group == "frozen_S" and plan != "curves":
                    continue
                i = min(ids, key=lambda j: (a[j], b[j], j))
                fm.append(
                    [
                        order,
                        int(swap),
                        plan,
                        group,
                        split,
                        block,
                        i,
                        LAWS[i].key,
                        int(valid[i]),
                        len(ids),
                        a[i],
                        b[i],
                    ]
                )
                state[plan, group, "center", split, block] = i
        for group in groups:
            if group == "frozen_S" and plan != "curves":
                continue
            for split in (
                ("full",)
                if group == "frozen_S"
                else ("full", "pair", "anion", "cation")
            ):
                mask = None if split == "full" else BIN
                v = assembled(e[None, :, :], state, (plan, group, "center"), split)[0]
                lab = [order, int(swap), plan, group, split]
                out.extend(scores(v, lab, mask))
                worst, mean = risk(np.stack([e[0], v]), BIN, terms, scale=scale)
                aggregate.append([*lab, worst[1], mean[1]])
    return fm, out, aggregate


def run():
    records = []
    summary = []
    results = []
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        for k, (order, swap) in enumerate(MAPS):
            jobs = [(j, order, swap) for j in range(1, len(LAWS))]
            data = [(residuals(LAWS[0]), True)] + pool.map(single, jobs, chunksize=3)
            e, valid = map(np.stack, zip(*data))
            if k == 0:
                np.testing.assert_allclose(
                    e[LAWS.index(SOFT_LAWS[0])], residuals(SOFT_LAWS[0])
                )
            fm, out, agg = summarize_block(e, valid, order, swap)
            records.extend(fm)
            summary.extend(out)
            results.extend(agg)
            if k % 4 == 0:
                print(k, order, swap, sum(valid), flush=True)
    head = "order swap plan scope split "
    save(
        "permutation_folds",
        head + "block index law eligible choices worst mean",
        records,
    )
    save("permutation_transfer", head + COLUMNS, summary)
    save("permutation_loss", head + "worst mean", results)
    tab = []
    for plan, scope, split in sorted({tuple(r[2:5]) for r in results}):
        rows = [r for r in results if r[2:5] == [plan, scope, split]]
        assert len(rows) == 48 and rows[0][:2] == [CODE, 0]
        for j, field in ((5, "worst"), (6, "mean")):
            v = np.array([r[j] for r in rows])
            dif = v - v[0]
            tab.append(
                [
                    plan,
                    scope,
                    split,
                    field,
                    v[0],
                    v.min(),
                    np.median(v),
                    v.max(),
                    sum(dif < -1.0e-10),
                    sum(abs(dif) <= 1.0e-10),
                    sum(dif > 1.0e-10),
                ]
            )
    save(
        "permutation_order",
        "plan scope split field actual best median worst better tied worse",
        tab,
    )


if __name__ == "__main__":
    run()
