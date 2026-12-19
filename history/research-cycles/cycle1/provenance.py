"""Event-qualified panels, with no routing by error or predicted phase."""

import re
from context40 import INPUT, OUT, DATA, IDS, records, read, save, scores, np

SUPPLEMENT = {13: "S5", 19: "S6", 92: "S4", 93: "S4", 119: "S3", 120: "S3"}
JREF = {
    "4204": "multiple",
    "2773": "multiple",
    "2736": "multiple",
    "4665": "1090",
    "3877": "2378",
    "3959": "1230",
    "3282": "897",
    "1876": "multiple",
    "1564": "1223",
    "4250": "multiple",
    "2850": "61",
    "3776": "789",
    "2548": "multiple",
    "1863": "2843",
    "2744": "789",
    "5025": "1918",
    "1616": "2763",
    "4049": "1918",
    "2349": "512",
    "2434": "2917",
    "2463": "2917",
    "2498": "2917",
    "1448": "2819",
    "1494": "3088",
    "3200": "2714",
}


def classify(i):
    q = DATA[i]
    u = q.source
    if i in SUPPLEMENT:
        rows = read(INPUT / "dixon.csv")
        m = [
            r
            for r in rows
            if r["table"] == SUPPLEMENT[i]
            and r["event"] == "liquidus"
            and r["mode"] == "heat"
            and abs(float(r["T"]) - q.t) < 1.0e-6
        ]
        assert len(m) == 1
        xx = [float(m[0][s]) for s in ("Li", "Na", "K", "Cs") if float(m[0][s]) > 0]
        assert np.max(abs(np.asarray(xx) - q.x)) < 1.0e-9
        return "table_heat", "Dixon", SUPPLEMENT[i], "reported heating liquidus"
    if 105 <= i <= 109:
        r = read(INPUT / "lipkina.csv")[i - 105]
        assert abs(float(r["T"]) - q.t) < 1e-8 and abs(float(r["xCs"]) - q.x[1]) < 1e-8
        return (
            "table_star" if r["star"] == "1" else "table_dsc",
            "Lipkina",
            "5.2 row " + r["point"],
            "liquidus, retain star flag",
        )
    if 659 <= i <= 673:
        mode = q.tag.split("_")[1]
        r = next(
            q0
            for q0 in read(INPUT / "kang.csv")
            if abs(float(q0["Rb_percent"]) / 100 - q.x[1]) < 1.0e-9
        )
        assert abs(float(r["liquid_" + mode]) + 273.15 - q.t) < 1e-7
        return "table_" + mode, "Kang", "Table 1", "reported liquidus " + mode
    if i == 768:
        assert abs(float(read(INPUT / "inl.csv")[0]["endset"]) + 273.15 - q.t) < 1e-7
        return "intercept", "Tolman", "Table 1", "zero-rate endset"
    if u in JREF and q.tag != "curve":
        return (
            "compiled",
            "Janz-" + JREF[u],
            "Table I " + u,
            "compiled eutectic, source event unresolved",
        )
    if u.startswith("OR3"):
        return "reported_invariant", "Barton", u, "preliminary eutectic"
    if i == 17:
        return "reported_invariant", "CALPHAD2016", u, "verify original event"
    if i in (14, 15):
        return (
            "reported_invariant",
            "Dixon_ref" + ("55" if i == 14 else "56"),
            u,
            "eutectic",
        )
    if q.tag in ("both", "S5"):
        fam = {
            "8a": "55",
            "8b": "55",
            "10a": "56",
            "10b": "57",
            "10c": "56",
            "10d": "57",
        }
        return (
            "plot_ternary",
            ("Dixon_ref" + fam[u] if u in fam else "Dixon-family"),
            "Fig " + u,
            "upper symbol, 6b ratio contested" if u == "6b" else "upper symbol",
        )
    if u.startswith("SP") and u[2:].isdigit():
        return "review_contact", "SP_ref" + u[2:], u, "review contact"
    if re.fullmatch("[0-9]+", u):
        return "plot_binary", "SP_ref" + u, u, "review diagram symbol"
    if u == "SP":
        return (
            "plot_binary",
            "SP_ref" + ("49" if q.s == "NC" else "60"),
            u,
            "review diagram symbol",
        )
    if u in ("upper", "square", "L4"):
        return (
            "plot_binary",
            "Deadmore" if u == "square" else "Lipkina",
            u,
            "upper symbol",
        )
    assert u in ("old", "earlier")
    return (
        "plot_binary",
        "legacy_" + q.s,
        u,
        "inherited symbol, primary source unresolved",
    )


def ledger():
    out = []
    for i in sorted(IDS):
        kind, group, locator, event = classify(i)
        r = records[i]
        out.append(
            dict(
                id=i,
                system=r["cations"] + "-" + r["anion"],
                original=r["source"],
                event_class=kind,
                family_hint=group,
                locator=locator,
                event=event,
                table=int(kind in ("table_heat", "table_cool", "table_dsc")),
                extended=int(
                    kind
                    in (
                        "table_heat",
                        "table_cool",
                        "table_dsc",
                        "table_star",
                        "intercept",
                    )
                ),
                width_K=r["width_K"],
                T_K=r["T_K"],
            )
        )
    assert len(out) == 391 and len({r["id"] for r in out}) == 391
    return out


def panels(out):
    yield "full", list(IDS)
    for v in ("table", "extended"):
        yield v, [q["id"] for q in out if q[v]]
    for name in sorted({q["event_class"] for q in out}):
        yield name, [q["id"] for q in out if q["event_class"] == name]
    for a in ["F", "Cl"]:
        for n in range(2, 5):
            yield a + str(n), [i for i in IDS if DATA[i].a == a and len(DATA[i].s) == n]
    for name in ["Dixon", "Kang", "Lipkina"]:
        yield (
            "table_" + name,
            [q["id"] for q in out if q["family_hint"] == name and q["table"]],
        )


def compare(out):
    rows = []
    for panel, ids in panels(out):
        if not ids:
            continue
        for m in ["study38", "SP"]:
            rows.append(
                scores(ids, [float(records[i][m + "_error_K"]) for i in ids], m, panel)
            )
    return rows


if __name__ == "__main__":
    rows = ledger()
    ss = compare(rows)
    save(OUT / "event_map.csv", rows)
    save(OUT / "panel_scores.csv", ss)
    for q in ss:
        if q["panel"] in ("full", "table", "extended", "plot_ternary", "table_Kang"):
            print(*q.values())
