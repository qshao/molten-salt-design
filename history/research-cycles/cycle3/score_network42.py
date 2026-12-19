"""Score measured endpoints and all historical LN, NK and LK curves."""

from network42 import NET
from path42 import run, measures
from chloride_phase42 import upper42
from context42 import IDS, DATA, OUT, save, scores, fmt
import numpy as np
import multiprocessing as mp

SELECTION = ["38", "SP", "swapLN", "swapLK", "Lu", "LuSP", *NET]


def old(p):
    name, solid = p
    rows = []
    for i in IDS:
        q = DATA[i]
        if q.a != "Cl" or not set(q.s) <= set("LNK"):
            continue
        s = q.s
        x = np.array(q.x)
        t, k, y = upper42(name, solid, s, x)
        rows.append(
            dict(
                model=name,
                sol=solid,
                id=i,
                s=s,
                x=fmt(x),
                t=q.t,
                pred=t,
                e=t - q.t,
                phase=k,
                y=fmt(y),
                source=q.source,
            )
        )
    return rows


def execute(p):
    return run(p), old(p)


def main():
    with mp.Pool(4) as pool:
        parts = pool.map(execute, [(m, k) for m in SELECTION for k in ["base", "Lu"]])
    rows = []
    hist = []
    out = []
    older = []
    for r, g in parts:
        rows += r
        hist += g
        nm = r[0]["model"]
        s = r[0]["sol"]
        for v in ["LN", "LK", "NK", "LNK", "all"]:
            u = [q for q in g if q["s"] == v or v == "all"]
            older.append(
                dict(
                    s=v,
                    solid=s,
                    **scores([q["id"] for q in u], [q["e"] for q in u], nm, "old"),
                )
            )
        for group in ["Lu", "LuB", "LuT", "Ding"]:
            for kind in (
                ("onset", "secondary")
                if group == "Ding"
                else ("onset", "upper", "both")
            ):
                p = {
                    "onset": ["e_onset"],
                    "upper": ["e_upper"],
                    "secondary": ["minus_secondary"],
                    "both": ["e_onset", "e_upper"],
                }[kind]
                a = [
                    (q[k], q["id"], k, q["s"])
                    for q in r
                    if q["id"].startswith(group)
                    for k in p
                    if q[k] != ""
                ]
                v, i, h, _ = max(a, key=lambda q: abs(q[0]))
                keys = sorted(set(v[-1] for v in a))
                out.append(
                    dict(
                        model=nm,
                        solid=s,
                        group=group,
                        metric=kind,
                        worst=i,
                        event=h,
                        equal_rms=np.mean(
                            [
                                np.mean([q[0] ** 2 for q in a if q[-1] == k])
                                for k in keys
                            ]
                        )
                        ** 0.5,
                        allpass=sum(
                            max(abs(q[0]) for q in a if q[-1] == k) < 10 for k in keys
                        ),
                        **measures([q[0] for q in a]),
                    )
                )
        if s == "Lu":
            print(
                nm,
                [
                    (q["n10"], round(q["peak"], 2))
                    for q in out[-11:]
                    if (q["group"], q["metric"])
                    in [
                        ("Lu", "both"),
                        ("LuT", "upper"),
                        ("Ding", "onset"),
                        ("Ding", "secondary"),
                    ]
                ],
                round(older[-1]["rms_K"], 2),
                round(older[-1]["peak_K"], 2),
            )
    save(OUT / "net_history.csv", hist)
    save(OUT / "net_history_scores.csv", older)
    save(OUT / "net_events.csv", rows)
    save(OUT / "net_scores.csv", out)


if __name__ == "__main__":
    main()
