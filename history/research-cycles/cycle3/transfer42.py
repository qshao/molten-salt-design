"""Use cycle 3 model readers without modifying earlier score files."""

from context42 import read, OUT, save
from trimer42 import TRI
from path42 import run
from shared42 import data
from score_network42 import old
from basin42 import metrics
import multiprocessing as mp


def evaluate(name):
    a = run((name, "base"))
    b = old((name, "base"))
    rx, u, v = data((name, 100000))
    events = []
    logs = []
    hist = []
    for W, tab, prev in [(0, a, b), (100000, u, v)]:
        for q in tab:
            events.append(
                dict(
                    model=name,
                    W=W,
                    id=q["id"],
                    s=q["s"],
                    e_onset=q["e_onset"],
                    e_upper=q["e_upper"],
                    secondary=q["minus_secondary"],
                    span=q["span"],
                    low=q["lower"] if W else q["pred_onset"],
                    top=q["upper"] if W else q["pred_upper"],
                    y=q["y"],
                )
            )
        hist.extend(
            [dict(model=name, W=W, id=q["id"], s=q["s"], e=q["e"]) for q in prev]
        )
        base = [
            q
            for q in read(OUT / "basin_temperatures.csv")
            if q["model"] == "38" and int(q["W"]) == W and q["te"]
        ]
        r = [("B" + q["id"], "LK", float(q["e"])) for q in base]
        o = [(q["id"], q["s"], q["e"]) for q in prev]
        l = [
            (q["id"] + "_" + k, q["s"], q[k])
            for q in tab
            if q["id"].startswith("Lu")
            for k in ["e_onset", "e_upper"]
            if q[k] != ""
        ]
        d = [(q["id"], q["s"], q["e_onset"]) for q in tab if q["id"].startswith("Ding")]
        s = [
            (q["id"], q["s"], q["minus_secondary"])
            for q in tab
            if q["id"].startswith("Ding") and q["minus_secondary"] != ""
        ]
        for panel, values in [
            ("old", o),
            ("Lu", l),
            ("Basin", r),
            ("Ding", d),
            ("secondary", s),
            ("LuT", [q for q in l if q[1] == "LNK"]),
            ("numerical", l + r),
            ("all", l + r + o),
        ]:
            logs.append(
                dict(
                    model=name,
                    W=W,
                    panel=panel,
                    **metrics(values, 2.0 if panel == "Basin" else None),
                )
            )
    return events, hist, rx, logs


def main():
    with mp.Pool(4) as p:
        out = p.map(evaluate, list(TRI))
    for j, k in enumerate(["events", "history", "reactions", "scores"]):
        save(OUT / ("tri_" + k + ".csv"), [q for r in out for q in r[j]])
    for r in out:
        print(
            r[0][0]["model"],
            [
                (q["W"], round(q["peak"], 2), round(q["rms"], 2), int(q["pass10"]))
                for q in r[3]
                if q["panel"] in ["LuT", "all"]
            ],
        )


if __name__ == "__main__":
    main()
