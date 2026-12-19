"""Post-search shape ablation and restricted-pool sensitivity."""

from search import (
    BINKEY,
    DATA,
    IDS,
    Model,
    OUT,
    errors,
    library,
    read,
    selection,
    shapes,
)


def restricted():
    ms, cost, _ = library()
    ref = errors(OUT)["study38"]
    cost["study38"] = 10
    E = {"study38": ref}
    cache = {
        (int(z["id"]), z["nodes"], z["pairs"]): float(z["error_K"])
        for z in read(OUT / "roots.csv")
    }
    for n, m in ms.items():
        if BINKEY["nk"] in m.pairs:
            continue
        e = {}
        for i in IDS:
            p, b = m.local(DATA[i].s, DATA[i].a)
            e[i] = cache[i, " ".join(p), str(b)] if p or b else ref[i]
        E[n] = e
    selection(E, cost, OUT / "without_NK")


def cuts():
    ms = library()[0]
    d = OUT / "ablate"
    d.mkdir(exist_ok=True)
    pool = {"study38": Model()}
    for name in [
        "archive_lc_log2_half",
        "archive_lc_avg0_half",
        "archive_lc_avg5_half",
        "archive_both_log2_half",
        "archive_old_avg0_half",
        "archive_lc_avg0_none",
    ]:
        pool[name] = ms[name]
    shapes.OUT = d
    shapes.run(pool, "")


if __name__ == "__main__":
    restricted()
    cuts()
