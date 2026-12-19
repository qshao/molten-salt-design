"""All numerical liquidus temperatures from three archived tabulations.

Preserve measurements duplicated in the 391 entries and label the extra
observations. Reference comparison only, no assertion of a fresh holdout.
"""

from collections import defaultdict
import numpy as np
from context40 import OUT, INPUT, DATA, MODEL, records, read, save, fmt, upper, sp
from provenance import ledger


def tables():
    initial = ledger()
    for j, q in enumerate(read(INPUT / "dixon.csv")):
        if q["event"] != "liquidus":
            continue
        z = np.array([float(q[k]) for k in ["Li", "Na", "K", "Cs"]])
        x = z[z > 0]
        s = "".join(k for k, v in zip("LNKC", z) if v > 0)
        matches = [
            r["id"]
            for r in initial
            if r["family_hint"] == "Dixon"
            and r["locator"] == q["table"]
            and r["event_class"] == "table_" + q["mode"]
            and abs(DATA[r["id"]].t - float(q["T"])) < 0.001
        ]
        assert len(matches) <= 1
        item = matches[0] if matches else "D" + str(j)
        yield (
            str(item),
            s,
            "F",
            x,
            float(q["T"]),
            float(q["width"] or "nan"),
            "Dixon",
            q["mode"],
            q["table"],
            int(bool(matches)),
        )
    for r in initial:
        if r["table"] and r["family_hint"] != "Dixon":
            i = r["id"]
            q = DATA[i]
            yield (
                str(i),
                q.s,
                q.a,
                np.array(q.x),
                q.t,
                q.width,
                r["family_hint"],
                r["event_class"][6:],
                r["locator"],
                1,
            )


def build(models):
    data = []
    for i, s, a, x, t, width, source, mode, table, original in tables():
        assert abs(sum(x) - 1) < 1e-12
        for tag, model in models.items():
            pred, phase = upper(model, s, a, x)
            if original and tag in ("study38", "SP"):
                assert abs(pred - t - float(records[int(i)][tag + "_error_K"])) < 1e-6
            data.append(
                dict(
                    id=i,
                    system=s + "-" + a,
                    feed=fmt(x),
                    table=table,
                    family=source,
                    mode=mode,
                    original=original,
                    T_K=t,
                    width_K=width,
                    model=tag,
                    predicted_K=pred,
                    phase=phase,
                    error_K=pred - t,
                )
            )
    return data


def stats(tag, rows):
    e = np.array([r["error_K"] for r in rows])
    systems = defaultdict(list)
    width = []
    family = defaultdict(list)
    for r in rows:
        systems[r["system"]].append(r["error_K"])
        family[r["family"]].append(r["error_K"])
        if np.isfinite(r["width_K"]):
            width.append(abs(r["error_K"]) - r["width_K"])
    peaks = sorted([(max(map(abs, q)), k) for k, q in systems.items()], reverse=True)
    return dict(
        panel=tag,
        model=rows[0]["model"],
        n=len(rows),
        systems=len(systems),
        families=len(family),
        point=np.mean(e**2) ** 0.5,
        equal_system=np.mean([np.mean(np.square(q)) for q in systems.values()]) ** 0.5,
        equal_family=np.mean([np.mean(np.square(q)) for q in family.values()]) ** 0.5,
        peak=max(abs(e)),
        worst_id=rows[np.argmax(abs(e))]["id"],
        worst_three=" ".join(f"{k}={v:.4f}" for v, k in peaks[:3]),
        above40=int(sum(abs(e) > 40)),
        pass_count=int(sum(abs(e) < 10)),
        pass_system=sum(v < 10 for v, k in peaks),
        widths=len(width),
        inside=sum(int(v <= 0) for v in width),
        max_beyond=max([0.0] + width) if width else "",
    )


def compare(data):
    out = []
    for m in sorted(set(r["model"] for r in data)):
        rows = [r for r in data if r["model"] == m]
        assert (
            len(rows) == 29
            and len(set(r["id"] for r in rows)) == 29
            and sum(r["original"] for r in rows) == 24
        )
        for panel, f in [
            ("all", lambda r: True),
            ("ledger", lambda r: r["original"]),
            ("supplemental", lambda r: not r["original"]),
            ("heating_plus_DSC", lambda r: r["mode"] != "cool"),
            ("cool", lambda r: r["mode"] == "cool"),
            ("Dixon", lambda r: r["family"] == "Dixon"),
            ("Kang", lambda r: r["family"] == "Kang"),
            ("Lipkina", lambda r: r["family"] == "Lipkina"),
        ]:
            out.append(stats(panel, list(filter(f, rows))))
    return out


if __name__ == "__main__":
    rows = build({"study38": MODEL, "SP": sp})
    save(OUT / "numerical.csv", rows)
    ss = compare(rows)
    save(OUT / "numerical_scores.csv", ss)
    for q in ss:
        if q["panel"] == "all":
            print(q)
    for q in rows:
        if not q["original"] and q["model"] == "study38":
            print(q["id"], q["table"], q["T_K"], q["error_K"])
