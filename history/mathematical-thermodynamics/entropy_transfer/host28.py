"""Run the six previous groups through each frozen host restriction."""

import numpy as np
from base28 import save, metrics
from base27 import data
from transfer28 import Trial, at_tie
from competition import highest
from isolated28 import SIZES
from phase import NOMINAL, ASSAY
from assembly import METHODS

DROP = [
    (0.75, 1158.0, 1344.0, 69.1, 4.6),
    (0.5, 884.0, 1083.0, 77.1, 5.8),
    (0.25, 1157.0, 1330.0, 75.0, 5.5),
]


def groups(q, method, mode="full"):
    # Restrict the exact host, including the same coefficients and same projection.
    c = q.crust("LNK", method)
    m = c.model

    def edge(x):
        return np.stack((x, np.zeros_like(x), 1.0 - x), axis=-1)

    def enthalpy(x, t):
        return m.build(edge(x)).bulk(t)[1]

    for t, (x, y, w) in data(mode).items():
        for a, b, u, v in zip(x, y, enthalpy(x, t), w, strict=True):
            yield "H" + str(t), a, b, u, v
    for a, lo, hi, y, w in DROP:
        cp = (enthalpy(a, hi) - enthalpy(a, lo)) / (hi - lo) + edge(a) @ m.cp(c.ref)
        yield "Cp", a, y, cp, w
    yield "assay", "", 749.05, float(highest(c.prepare(ASSAY), 550.0)[0]), 2.1
    _, z, status = at_tie(c, "primary")
    assert status == "ok" and z["kind"] == "eutectic"
    yield "fusion", "", 18180.0, z["amounts"] @ z["latent"], 630.0


def full():
    for law in ("root", "legacy"):
        for size in ("edge", *SIZES):
            if size == "flat" and law == "legacy":
                continue
            for host in (
                (False, True)
                if size in ("edge", "bridge", "common", "flat")
                else (False,)
            ):
                for r in ("off", "born", "large:optical:6", "all:born:4"):
                    q = Trial(law, law, size=size, response=r, host=host)
                    for method in (
                        METHODS if host and r == "large:optical:6" else ("kohler",)
                    ):
                        yield q, method
    for method in ("kohler", "first", "last"):
        for size in ("bridge", "common"):
            yield (
                Trial(
                    "rootD",
                    "root",
                    size=size,
                    response="large:optical:6",
                    host=True,
                    reference="D",
                ),
                method,
            )


def main():
    sums = []
    raw = []
    grp = []
    for q, method in full():
        c = q.crust("LNK", method)
        key = [q.label, q.size, int(q.host), q.response, method, c.model.count]
        _, z, status = at_tie(c, "primary")
        a = list(groups(q, method))
        p = {}
        for group, x, y, u, w in a:
            e = (u - y) / w
            p.setdefault(group, []).append(e)
            raw.append(key + [group, x, y, u, w, u - y, e])
        v = np.concatenate(list(p.values()))
        assert len(v) == 30
        by = [metrics(y)[0] for y in p.values()]
        grp.append(key + by + [max(abs(np.array(y))) for y in p.values()])
        h = metrics([u - y for g, _, y, u, w in a if g.startswith("H")])
        rms, _, _, top, worst = metrics(v)
        one, two, three = (sum(abs(v) > w) for w in (1.0, 1.5, 2.0))
        safe = max(by) <= 1.0 and two <= 1 and three == 0
        sums.append(
            key
            + [
                rms,
                worst,
                top,
                max(by),
                one,
                two,
                three,
                int(safe),
                h[0],
                h[-1],
                *z["x"],
                z["t"],
                float(highest(c.prepare(NOMINAL), 550.0)[0]),
                a[-2][3],
                a[-1][3],
            ]
        )
    key = "law size host response method count "
    save(
        "host_six",
        key
        + "rms peak top3 group_peak one one_half two pass J_rms J_peak xLi xNa xK tie nominal assay latent",
        sums,
    )
    save("host_data", key + "group xLi measured predicted scale err z", raw)
    labels = "H1121 H1176 H1360 Cp assay fusion".split()
    save(
        "host_groups",
        key + " ".join(["rms_" + g for g in labels] + ["max_" + g for g in labels]),
        grp,
    )


if __name__ == "__main__":
    main()
