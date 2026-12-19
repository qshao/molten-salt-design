"""How distinct three-cation environments enter a single Gibbs function."""

from core import features, TRIPLES


def assign(f, geometry, flex, weak):
    # Classification is independent of temperature, composition and available data.
    if f[geometry + "01"] < f[geometry + "12"]:
        return flex
    if f["gap02"] < 0:
        return weak
    if f["gap01"] > f["gap02"]:
        return "q21"
    if f["field02"] > 1:
        return "q20"
    return "none"


def routing(geom, flex, weak, desc=features):
    return {pair: assign(desc(*pair), geom, flex, weak) for pair in TRIPLES}


def bridge(d, desc=features):
    # With no repeat preference, allow a single collective relaxation channel if
    # only the outer pair strains more than the mean fusion enthalpy.
    return {
        k: "b7"
        if v == "none"
        and desc(*k)["strain02"] > 1
        and max(desc(*k)["strain01"], desc(*k)["strain12"]) < 1
        and desc(*k)["gap02"] > desc(*k)["gap01"]
        else v
        for k, v in d.items()
    }


def grammar():
    yield "off", {k: "none" for k in TRIPLES}
    for geom in ["strain", "field"]:
        for flex in ["none", "m10", "q10", "a10"]:
            for weak in [
                "none",
                "c21",
                "a01",
                "q21",
                "q01",
                "b5",
                "b4",
                "b3",
                "b2",
                "b1",
                "m20",
            ]:
                d = routing(geom, flex, weak)
                yield geom + "_" + flex + "_" + weak, d
                if geom == "field" and flex == "m10":
                    yield "bridge_" + weak, bridge(d)


def selected():
    d = dict(grammar())
    return {
        "V12": ("V12", d["off"]),
        "JV12": ("JV12", d["off"]),
        "Study37": (
            "V12",
            {k: "q21" if k == ("LKC", "F") else "none" for k in TRIPLES},
        ),
        "bridge": ("V12", d["bridge_b5"]),
        "bridge4": ("V12", d["bridge_b4"]),
        "entropy": ("V12", d["field_m10_b5"]),
        "loss2": ("V12", d["field_m10_b4"]),
        "annealed": ("V12", d["field_m10_a01"]),
        "linear": ("V12", d["field_q10_a01"]),
        "centered": ("JV12", d["field_m10_c21"]),
    }
