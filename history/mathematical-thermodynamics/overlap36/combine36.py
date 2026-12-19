"""Last test of the composition of selected nodes. No fitted weights."""

import os
import tempfile
import subprocess
import multiprocessing as mp
from dataclasses import dataclass
import numpy as np
from ladder35 import save, R
from volume36 import shift, Volume, ORDER
from enclose36 import V1, V12, serialize
from neighbor36 import Neighbor, coeff
from audit36 import DATA, KEY, SYSTEM, ANION, MASKS
from ten36 import VALID, BINARY, EXTRA, COLUMNS, stats
from arrests36 import upper, LOW, vapor, tie
from cluster_checks36 import MODES, choose, M
from rubidium36 import drives

NEIGHBORS = {
    "": Neighbor("C1"),
    "J": Neighbor("C1", "joint", "spring", 1),
    "S": Neighbor("C1", "competition", "spring", -1),
    "D": Neighbor("C1", "competition", "length", -1),
}
VOLS = {"C1": Volume(), "V1": V1, "V12": V12}


@dataclass(frozen=True)
class Combo:
    site: str
    vol: str

    @property
    def key(self):
        return self.site + self.vol

    def __call__(self, s, a, x, t):
        return (
            NEIGHBORS[self.site](s, a, x, t) + R * t * shift(VOLS[self.vol], s, a, x)[0]
        )


def check(task):
    exe, model, a, t0, t1 = task
    odd = coeff(NEIGHBORS[model.site], ORDER, a)
    info = serialize(VOLS[model.vol], a, t0, t1, 0.10, odd=odd)
    r = subprocess.run(
        [exe], input=info, text=True, capture_output=True, check=True
    ).stdout.split()
    return [model.key, a, t0, t1, 0.10, *map(int, r[:3]), "/".join(r[3:])]


def measure(law):
    e = np.full(len(DATA), np.nan)
    points = []
    scores = []
    status, q = tie(LOW, law)
    assert q is not None
    for i in np.flatnonzero(EXTRA):
        r = DATA[i]
        x = np.array(r.x)
        t, k = upper(law, r.s, r.a, x)
        e[i] = t - r.t

        def drive(v):
            return max(drives(r.s, r.a, law(r.s, r.a, x, v), v).values())

        u = np.array([drive(v) for v in np.linspace(400.0, 1550.0, 24)])
        points.append(
            [
                law.key,
                i,
                r.s,
                r.a,
                r.tag,
                t,
                k,
                e[i],
                int(abs(e[i]) < 10),
                np.count_nonzero(np.diff(u >= 0)),
                (drive(t - 0.01) - drive(t + 0.01)) / 0.02,
            ]
        )
    for tag, mask in [
        ("combined", VALID),
        ("binary", BINARY),
        ("all_binary", VALID & ~M),
        ("transfer", MASKS["transfer"]),
        ("sections", MASKS["section_S5"]),
        ("larger", M),
        ("variants", EXTRA),
        ("three", M & (np.char.str_len(SYSTEM) == 3)),
        ("four", M & (np.char.str_len(SYSTEM) == 4)),
    ]:
        scores.append([law.key, status, q[4], q[1], vapor(law), tag, *stats(e, mask)])
    return e, scores, points


def folds():
    for k in np.unique(KEY[VALID]):
        yield "system", k, KEY == k
    for k in ("F", "Cl"):
        yield "anion", k, ANION == k
    for k in ORDER:
        yield "cation", k, np.char.find(SYSTEM, k) >= 0


def main():
    with tempfile.TemporaryDirectory() as root:
        path = root + "/test"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-ffp-contract=off",
                "-O3",
                "curvature36.cpp",
                "-o",
                path,
            ],
            check=True,
        )
        jobs = []
        laws = [Combo(k, v) for k in NEIGHBORS for v in VOLS]
        for model in laws:
            if model.site and model.vol != "C1":
                for a in ("F", "Cl"):
                    for lo, hi in (
                        (450, 500),
                        (500, 600),
                        (600, 750),
                        (750, 1000),
                        (1000, 1250),
                        (1250, 1500),
                    ):
                        jobs.append((path, model, a, lo, hi))
        with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
            cert = pool.map(check, jobs, chunksize=1)
            save(
                "combo_certificate",
                "law a Tlo Thi fraction success boxes depth failure",
                cert,
            )
            out = pool.map(measure, laws)
    save(
        "combo_scores",
        "law status kind low_T pressure group " + COLUMNS,
        [q for _, r, _ in out for q in r],
    )
    save(
        "combo_points",
        "law id s a tag T solid error under10 roots slope",
        [q for _, _, r in out for q in r],
    )
    bad = {r[0] for r in cert if not r[5]}
    selected = [v.key for v in laws if v.key not in bad]
    E = np.array([r[0] for law, r in zip(laws, out) if law.key not in bad])
    trace = []
    choices = []
    for mode in MODES:
        for kind in ("fit", "system", "anion", "cation"):
            e = np.full(len(DATA), np.nan)
            for typ, k, m in [("fit", "all", VALID), *folds()]:
                if typ != kind:
                    continue
                train = VALID if typ == "fit" else VALID & ~m
                j = choose(E, train, mode)
                for i in np.flatnonzero(VALID & m):
                    v = E[j, i]
                    trace.append([mode, typ, k, train.sum(), selected[j], i, v])
                    if not np.isfinite(e[i]) or abs(e[i]) < abs(v):
                        e[i] = v
            assert np.all(np.isfinite(e[VALID]))
            for group, m in [
                ("combined", VALID),
                ("larger", M),
                ("binary", BINARY),
                ("transfer", MASKS["transfer"]),
            ]:
                choices.append([len(selected), mode, kind, group, *stats(e, m)])
    save("combo_transfer", "count mode omit group " + COLUMNS, choices)
    save("combo_folds", "mode omit held n_train law id error", trace)


if __name__ == "__main__":
    main()
