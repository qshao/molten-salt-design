"""New DTA and DSC series and independent phase comparison."""

from context42 import OUT, save, upper, fmt
from chloride_phase42 import MODELS, get, dry, pure, branch
import numpy as np


def records():
    for i, (c, h, t) in enumerate(
        [
            (0.29, 821.8, None),
            (0.41, 827.1, 877.5),
            (0.52, 834.3, 922.1),
            (0.6, 842.3, 944.6),
            (0.76, 889.2, 996.0),
        ]
    ):
        yield "LuB" + str(i + 1), "LN", np.array([1 - c, c]), h, t, None
    for i, (l, n, h, t) in enumerate(
        [
            (0.66, 0.09, 622.9, 707.2),
            (0.43, 0.09, 622.5, 753.5),
            (0.55, 0.09, 621.3, None),
            (0.55, 0.27, 621.7, 788.7),
            (0.55, 0.18, 620.9, 713.0),
        ]
    ):
        yield "LuT" + str(i + 1), "LNK", np.array([l, n, 1 - l - n]), h, t, None
    for l, n, h, c, s in [
        (0.592, 0, 354.8, 348.3, None),
        (0.562, 5, 351.9, 344.6, None),
        (0.539, 9, 352.4, 348.3, None),
        (0.517, 12.6, 352.1, 351.3, 372.1),
        (0.503, 15, 352.1, 352.9, 401.5),
        (0.48, 19, 352.1, 353.6, 418.1),
    ]:
        x = np.array([l, n / 100, 1 - l - n / 100] if n else [l, 1 - l])
        yield (
            "Ding" + str(n),
            ("LNK" if n else "LK"),
            x,
            h + 273.15,
            None,
            (c + 273.15, s + 273.15 if s else None),
        )


def run(p):
    name, sol = p
    rows = []
    for i, s, x, h, t, c in records():
        u, phase, y, o, b = get(name, sol, s, x)
        if sol == "base":
            pred, k = upper(MODELS[name], s, "Cl", x)
            assert abs(pred - u) < 1e-6 and k == phase
        m, occ, gap = dry(s, tuple(x), o, sol)
        assert np.max(abs(MODELS[name](s, "Cl", b, o) - m)) < 1.0e-4
        if s == "LNK":
            # Locate L/N phases on the stability boundary, reconstruct the solid fractions.
            yk = branch("K", o, sol, m[1] + pure(s, o)[1])[0][1]
            wk = x[2] / (1 - yk)
            yn = 1 - x[0] / (1 - wk)
            opts = branch("L", o, sol, m[1] + pure(s, o)[1])
            assert 0 <= wk <= 1
            if gap:
                (v0, y0), (v1, y1) = sorted(opts, key=lambda v: v[1])
                assert abs(v0 - v1) < 1e-4
                w1 = (1 - wk) * (yn - y0) / (y1 - y0)
                w0 = 1 - wk - w1
                assert min(w0, w1) > -1.0e-7
                Y = [[1 - y0, y0, 0], [1 - y1, y1, 0], [0, yk, 1 - yk]]
                weights = [w0, w1, wk]
            else:
                y0 = opts[0][1]
                Y = [[1 - y0, y0, 0], [0, yk, 1 - yk]]
                weights = [1 - wk, wk]
            assert max(abs(np.array(weights) @ Y - x)) < 1e-6
        else:
            Y = [x]
            weights = [1.0]
            assert not gap
            if s == "LK":
                Y = np.eye(2)
                weights = list(x)
        rows.append(
            dict(
                model=name,
                sol=sol,
                id=i,
                s=s,
                x=fmt(x),
                onset=h,
                obs="" if t is None else t,
                pred_onset=o,
                e_onset=o - h,
                pred_upper=u,
                e_upper="" if t is None else u - t,
                span=u - o,
                phase=phase,
                y=fmt(y),
                b=fmt(b),
                nsolid=len(weights),
                weights=fmt(weights),
                dry="|".join(fmt(z) for z in Y),
                cool="" if c is None else c[0],
                secondary="" if c is None or c[1] is None else c[1],
                minus_secondary="" if c is None or c[1] is None else u - c[1],
            )
        )
    return rows


def measures(err):
    e = np.array(err)
    return dict(
        n=len(e),
        rms=np.mean(e * e) ** 0.5,
        peak=max(abs(e)),
        mean=e.mean(),
        n10=sum(abs(e) < 10),
        n2=sum(abs(e) <= 2),
        n40=sum(abs(e) > 40),
    )


def summarize(rows):
    out = []
    for tag in MODELS:
        for sol in ["base", "Lu"]:
            s = [q for q in rows if q["model"] == tag and q["sol"] == sol]
            for source, key in [
                ("LuB", "e_upper"),
                ("LuB", "e_onset"),
                ("LuT", "e_upper"),
                ("LuT", "e_onset"),
                ("Lu", "e_upper"),
                ("Lu", "e_onset"),
                ("Ding", "e_onset"),
                ("Ding", "minus_secondary"),
            ]:
                a = [q for q in s if q["id"].startswith(source) and q[key] != ""]
                out.append(
                    dict(
                        model=tag,
                        solid=sol,
                        panel=source,
                        metric=key,
                        worst=max(a, key=lambda r: abs(r[key]))["id"],
                        **measures([q[key] for q in a]),
                    )
                )
            a = [
                (q[k], q["id"])
                for q in s
                if q["id"].startswith("Lu")
                for k in ["e_upper", "e_onset"]
                if q[k] != ""
            ]
            out.append(
                dict(
                    model=tag,
                    solid=sol,
                    panel="Lu",
                    metric="both",
                    worst=max(a, key=lambda r: abs(r[0]))[1],
                    **measures([v for v, k in a]),
                )
            )
    save(OUT / "new_sources.csv", out)
    for v in out:
        if v["metric"] == "both":
            print(
                v["model"],
                v["solid"],
                round(v["rms"], 2),
                round(v["peak"], 2),
                v["worst"],
                v["n10"],
                v["n40"],
            )


def main():
    import multiprocessing as mp

    todo = [(n, k) for n in MODELS for k in ["base", "Lu"]]
    with mp.Pool(4) as p:
        rows = [v for a in p.map(run, todo) for v in a]
    save(OUT / "new_thermal.csv", rows)
    summarize(rows)


if __name__ == "__main__":
    main()
