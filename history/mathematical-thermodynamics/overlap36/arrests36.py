"""Low and high events must be tested separately, with the same law and standards."""

import numpy as np
from scipy.optimize import brentq
from ladder35 import read, save
from events36 import TAGS, tie, locate, supported
from multi36 import host, U10, muggianu, observations
from audit36 import DATA, LAWS, KEY
from ten36 import VALID, EXTRA
from association36 import Cluster
from enclose36 import V1, V12
from rubidium36 import drives
from third36 import vapor

TESTS = {
    "C1": LAWS["C1"],
    "V12": V12,
    "V1": V1,
    "A3": Cluster("one", "net", 1),
    "SP": muggianu,
}
LOW = next(q for q in TAGS if q[1] == "LNKC" and q[2] == "light")
BASE_X = np.array([0.438, 0.054, 0.202, 0.306])


def upper(law, s, a, x):
    def dr(t):
        m = law(s, a, x, t)
        return max((d, k) for k, d in drives(s, a, m, t).items())

    t = brentq(lambda v: dr(v)[0], 400.0, 1550.0)
    return t, dr(t)[1]


def hosts():
    for r in read("dixon", "inputs"):
        if r["table"] == "S6" and r["event"] == "LiCsF2 MP":
            yield "S6", float(r["Cs"]), float(r["T"]), "peak"
    yield "INL", U10, float(read("inl", "inputs")[0]["onset"]) + 273.15, "onset"


def budget():
    # For any nonpositive liquid correction, one explicit trial quantity
    # suffices to rule out an entirely solid host. Use 1% liquid and solve
    # the residual lever problem, so feasibility does not depend on rounding.
    out = []
    for src, u, t, event in hosts():
        x = host(u)
        for delta in (-10.0, 0.0, 10.0):
            temp = t + delta
            m, Y, d = supported("LNKC", "F", temp, LOW[3])
            assert d < 1.0e-5
            dry = np.linalg.solve(Y.T, x)
            wet = np.linalg.solve(Y.T, x - 0.01 * BASE_X)
            assert min(*wet, *dry) > 0
            for name, law in TESTS.items():
                gap = BASE_X @ (law("LNKC", "F", BASE_X, temp) - m)
                out.append(
                    [
                        name,
                        src,
                        u,
                        t,
                        event,
                        delta,
                        temp,
                        min(dry),
                        min(wet),
                        d,
                        gap,
                        0.01 * gap,
                        int(gap < 0),
                    ]
                )
    save(
        "arrest_witness",
        "law source xCs target event delta T dry_min wet_min surplus gap trial_change excludes_dry",
        out,
    )


def contacts():
    out = []
    data = []
    for name, law in TESTS.items():
        press = vapor(law)
        for spec in TAGS:
            a, s, br, st, src = spec
            status, q = tie(spec, law)
            assert status == "ok" or name == "SP" or q is not None
            x, t, Y, phi, typ, margin, other = q
            ref = locate(src)
            y, tr, w = ref if ref else (np.full_like(x, np.nan), np.nan, "")
            v = upper(law, s, a, y)[0] if ref else np.nan
            dt = upper(law, s, a, x)[0] - t
            out.append(
                [
                    name,
                    s,
                    a,
                    br,
                    st,
                    src,
                    status,
                    typ,
                    w,
                    t,
                    tr,
                    t - tr,
                    np.max(abs(x - y)),
                    v,
                    v - tr,
                    dt,
                    min(phi),
                    margin,
                    "/".join(map(str, x)),
                ]
            )
            if spec == LOW:
                for r, u, T, event in hosts():
                    feed = host(u)
                    frac = np.linalg.solve(Y.T, feed)
                    tu, solid = upper(law, s, a, feed)
                    tr = (
                        DATA[19].t
                        if u == 0.1
                        else DATA[768].t
                        if r == "INL"
                        else np.nan
                    )
                    data.append(
                        [
                            name,
                            r,
                            u,
                            event,
                            T,
                            t,
                            t - T,
                            min(frac),
                            tr,
                            tu,
                            tu - tr,
                            solid,
                            press,
                        ]
                    )
    save(
        "arrest_values",
        "law source xCs class lower_obs lower_T lower_error lever_min upper_obs upper_T upper_error solid pressure",
        data,
    )
    save(
        "arrest_ties",
        "law s a branch solid source status type observed T ref error dx fixed fixed_error replay lever margin x",
        out,
    )


def low_binary():
    out = []
    for name in ("C1", "SP", "S", "C3", "Cinf"):
        library = [
            r
            for r in read("topology_switch")
            if r["law"] == name and r["type"] == "eutectic"
        ]

        def get(s, a):
            return [q for q in library if q["s"] == s and q["a"] == a]

        def add(s, a, x, ref, mode, src, w=np.nan):
            vals = [
                q
                for q in get(s, a)
                if min(float(q["yl"]), float(q["yr"]))
                < x
                < max(float(q["yl"]), float(q["yr"]))
            ]
            T = float(vals[0]["T"]) if len(vals) == 1 else np.nan
            out.append(
                [
                    name,
                    s,
                    a,
                    src,
                    mode,
                    x,
                    ref,
                    w,
                    len(vals),
                    T,
                    T - ref,
                    int(abs(T - ref) < 10),
                ]
            )

        for r in read("dixon", "inputs"):
            if r["event"] == "eutectic" and r["table"] in ("S3", "S4"):
                s = "LC" if r["table"] == "S3" else "KC"
                add(
                    s,
                    "F",
                    1 - float(r["Cs"]),
                    float(r["T"]),
                    r["mode"],
                    r["table"],
                    3.0,
                )
        for r in read("kang", "inputs"):
            for mode in ("heat", "cool"):
                val = r["solid_" + mode]
                if val != "-" and "*" not in val:
                    add(
                        "NR",
                        "Cl",
                        1 - float(r["Rb_percent"]) * 0.01,
                        float(val) + 273.15,
                        mode,
                        "Kang",
                    )
    save("arrest_binary", "law s a source mode x target width inside T error pass", out)


def additional():
    rows = []
    scores = []
    for name, law in TESTS.items():
        for src, ref, s, a, event, x, t, w in observations():
            if src != "Dixon":
                continue
            matches = [
                i
                for i in np.where(VALID)[0]
                if KEY[i] == s + a
                and abs(DATA[i].t - t) < 1e-6
                and np.max(abs(np.array(DATA[i].x) - x)) < 1e-8
            ]
            temp, phase = upper(law, s, a, x)
            rows.append(
                [
                    name,
                    ref,
                    s,
                    a,
                    event,
                    "/".join(map(str, x)),
                    t,
                    w,
                    temp,
                    temp - t,
                    int(abs(temp - t) < 10),
                    phase,
                    "/".join(map(str, matches)),
                ]
            )
        base = {
            int(q["id"]): float(q["error"])
            for q in read("audit_points")
            if q["law"] == (name if name in ("SP", "C1") else "C1")
        }
        e = np.array([base[i] for i in range(len(DATA))])
        if name not in ("SP", "C1"):
            for i in np.flatnonzero(EXTRA):
                q = DATA[i]
                if len(q.s) > 2:
                    e[i] = upper(law, q.s, q.a, np.array(q.x))[0] - q.t
        extra = np.array([v[9] for v in rows if v[-1] == "" and v[0] == name])
        for tag, m in (("core", VALID), ("variants", EXTRA)):
            z = np.r_[e[m], extra]
            scores.append(
                [
                    name,
                    tag,
                    m.sum(),
                    len(extra),
                    len(z),
                    np.sqrt(np.mean(z**2)),
                    abs(z).max(),
                    sum(abs(z) < 10),
                    sum(abs(z) >= 10),
                ]
            )
    save(
        "arrest_dixon",
        "law source s a mode x T width predicted error pass solid default_id",
        rows,
    )
    save("arrest_extended", "law group original extra n rms peak pass failed", scores)


def main():
    budget()
    contacts()
    low_binary()
    additional()


if __name__ == "__main__":
    main()
