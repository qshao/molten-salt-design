"""Search over subsets for the smallest conditional measurement design."""

from opponents import extreme, P, OUT, json
from every import certificate
from itertools import combinations
from multiprocessing import Pool
from check_every import check
from fractions import Fraction
import pandas as pd

allids = [v.id for v in P]


def bad(job):
    omit, L = job
    keep = [u for u in allids if u not in omit]
    for m in [40, 160]:
        for name in omit:
            s = [extreme(name, L, d, keep, m) for d in (-1, 1)]
            if s[1]["T"] - s[0]["T"] > 16.00025:
                return dict(name=name, L=L, sides=s, train=keep)
        if m == 40 and len(omit) <= 3:
            break
    return None


def test(job):
    keep, L = job
    try:
        seq = [v for v in P if v.id in keep]
        data = [certificate(seq, v, L) for v in P if v.id not in keep]
        a = [check(z, True) for z in json.loads(json.dumps(data), parse_float=Fraction)]
        return max(r["max_measurement_error"] for r in a), data
    except (AssertionError, ValueError, RuntimeError):
        return 1000, None


def run(L):
    witnesses = []
    info = []
    with Pool(5) as pool:
        for j in range(1, 12):
            tests = [
                k
                for k in combinations(allids, j)
                if all(not prev <= set(k) for prev in info)
            ]
            ans = pool.map(bad, [(k, L) for k in tests])
            remain = []
            for k, v in zip(tests, ans):
                if v is not None:
                    witnesses.append(v)
                    info.append(set(k))
                else:
                    remain.append([u for u in allids if u not in k])
            print(L, j, len(tests), len(remain), len(witnesses), flush=True)
            if not remain:
                break
            best = remain
        print("candidates", len(best), best[:3], flush=True)
        (OUT / f"design_lower{L}.json").write_text(json.dumps(witnesses))
        rank = pool.map(test, [(v, L) for v in best])
        a = [dict(keep=" ".join(v), radius=q) for v, (q, rec) in zip(best, rank)]
        z = pd.DataFrame(a).sort_values("radius")
        print(z.head(), flush=True)
        z.to_csv(OUT / f"design_search{L}.csv", index=False)
        chosen = min(rank, key=lambda w: w[0])
        if chosen[0] < 10:
            (OUT / f"design_upper{L}.json").write_text(json.dumps(chosen[1]))


if __name__ == "__main__":
    run(24)
