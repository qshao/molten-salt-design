"""Two correlated enthalpy levels. Keep the central asymmetry fixed per scenario."""

from multiprocessing import Pool
from functools import lru_cache
from itertools import product
import csv
import numpy as np
from base import TE, TB, H0, GB, HOT, OUT, D1, D2
from binary import score
from contact import calibrate, power, Kernel, center, NAMES, CONSTANTS, solve, weight
from ternary import Mixture, FIELDS
from coupled import Fluid, fit
from binary import SCORES

ETA = 2 * np.arctanh(calibrate()) / np.log(4.1 / 3.0)
PAR0 = {name: solve(*spec)[0] for name, spec in CONSTANTS.items()}
LOCAL = Fluid(n=1)
V0 = fit(LOCAL)[0] / 1.0e3


def build(name, dh, hot):
    nan = np.nan
    if name == "inverse":
        return power(hot, dh), [nan, nan, nan], 1
    if name == "star8":
        pars = fit(LOCAL, dh, hot, starts=[V0, [3.2, 0.04, 1.5], [2.5, 0.35, 0.9]])
        if len(pars) != 1:
            return None, [nan] * 3, len(pars)
        par = pars[0]

        @lru_cache(maxsize=2500)
        def f(t):
            return LOCAL.evaluate(0.5, t, par)[:3]

        return f, par, 1
    o = PAR0[name]
    starts = [(o.field / 1000, o.J / 1000), (0.01, 1.3), (0.35, 0.55), (0.2, 0.9)]
    res = solve(*CONSTANTS[name], hot=hot, dh=dh, starts=starts)
    if len(res) != 1:
        res = solve(*CONSTANTS[name], hot=hot, dh=dh)
    if len(res) != 1:
        return None, [nan] * 3, len(res)
    o = res[0]
    return center(o), [nan, o.field, o.J], 1


HEAD = "name i j shift hot roots induction h J gTE g1360 H_TE H1360 min_cp max_cp peak_T turns"


def go(args):
    name, i, j = args
    shift = (i - 10) * D1 / 10
    hot = HOT + ((j - 10) * D2 / 10 - shift) / 184
    f, par, n = build(name, shift, hot)
    a = weight(3, 4.1, ETA)
    pre = [name, i, j, shift, hot, n, *par]
    if n != 1:
        return [
            [
                *pre,
                *[np.nan]
                * (len(HEAD.split()) - len(pre) + len(SCORES.split()) + len(FIELDS.split())),
            ]
        ]
    assert abs(f(TB)[0] - GB) < 1.0e-4 and abs(f(1176)[1] - H0 - shift) < 1.0e-4
    assert abs((f(1360)[1] - f(1176)[1]) / 184 - hot) < 1e-6
    grid = np.r_[TE, np.arange(735.0, 1361.0, 5.0)]
    cp = np.array([f(t)[2] for t in grid])
    turns = np.sum(np.diff(cp)[:-1] * np.diff(cp)[1:] < 0)
    pre.extend(
        [f(TE)[0], f(1360)[0], f(TE)[1], f(1360)[1], min(cp), max(cp), grid[cp.argmax()], turns]
    )
    m = Mixture(f, ETA)
    return [[*pre, *score(Kernel(f, a)), *m.stats()]]


def run():
    fields = (HEAD + " " + SCORES + " " + FIELDS).split()
    assert len(set(fields)) == len(fields)
    with (OUT / "stress.csv").open("w", newline="") as f, Pool(7) as pool:
        w = csv.writer(f)
        w.writerow(fields)
        for i, batch in enumerate(pool.imap(go, product(NAMES, range(21), range(21)), chunksize=4)):
            for row in batch:
                assert len(row) == len(fields)
                w.writerow(row)
            if i % 147 == 0:
                f.flush()
                print(i, row[0], flush=True)


if __name__ == "__main__":
    run()
