"""Source, temperature and assignment stability of the joint constraint."""

from joint import sample, search, np, pd, OUT, Pool
from support import ledger, trial, MODELS


def tasks():
    for j in (750, 751):
        for m in (0.0, 0.1, 0.15, 0.2, 0.225, 0.25, 0.3, 0.4, 0.5, 0.7, 0.9):
            yield j, m, "main", 10, (), None
        for m in (0.15, 0.5):
            for a in (9.5, 10.25, 10.5, 11, 12, 12.5, 15):
                yield j, m, "temperature", a, (), None
            for label in (15, 749, 752, "10b", "10a"):
                yield j, m, "omit", 10, (label,), None
            for alt in ((0.22, 0.308, 0.472, 843.0), (0.21, 0.23, 0.56, 839.0)):
                yield j, m, "source", 10, (), alt


def runone(task):
    j, m, case, a, omit, alt = task
    x, y, s, ids = sample(j, omit, a, alt)
    rec = search(x, y, s, m, eps=0.015, limit=80)
    return dict(
        j=j,
        case=case,
        dt=a,
        omit=str(omit),
        alternative=str(alt),
        feeds=" ".join(map(str, ids)),
        **rec,
    )


def run():
    with Pool(3) as pool:
        v = pd.DataFrame(pool.map(runone, tasks()))
    v.to_csv(OUT / "joint.csv", index=False)
    print(
        v[(v.j == 750) & (v.m == 0.15)][
            ["case", "dt", "omit", "alternative", "lower", "upper", "pair_relax"]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
