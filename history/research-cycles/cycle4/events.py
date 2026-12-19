from lab import four, HERE, save
from lattice42 import MODELS, last
from coex42 import start
from path42 import records
from multiprocessing import Pool


def one(task):
    name, m, W = task
    MODELS[name] = m
    rows = []
    for i, s, x, h, t, c in records():
        if s != "LNK":
            continue
        f = start(name, W, x)
        top = last(name, s, x, W)[0]
        rows.append(
            dict(
                model=name,
                W=W,
                id=i,
                onset=f["t"],
                e_onset=f["t"] - h,
                last=top,
                e_last=top - t if t else "",
                mass=f["mass"],
                gap=f["gap"],
                curvature=f["curvature"],
            )
        )
    return rows


def events(models, out):
    with Pool(4) as pool:
        rows = sum(
            pool.map(
                one, [(k, m, W) for k, m in models.items() for W in [24700, 100000]]
            ),
            [],
        )
    save(out / "events.csv", rows)


if __name__ == "__main__":
    events(
        {
            k: m
            for k, m in four().items()
            if k in ["study38", "smallS", "netH", "revS", "core"]
        },
        HERE / "results",
    )
