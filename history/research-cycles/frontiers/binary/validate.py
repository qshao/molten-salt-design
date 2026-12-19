"""Numerical derivative, caloric and resolved binary-shape checks."""

from edge_contact import (
    c,
    R,
    OUT,
    FEEDS,
    EUT,
    CONTACT,
    contact,
    np,
    pd,
    drive,
    brentq,
    system,
    h,
)
import count_law as groups
import link_law as links
import project as proj
import caloric as heat
from multiprocessing import Pool
from dataclasses import dataclass
from functools import lru_cache


def options():
    for k, m in c.ps.controls().items():
        yield k, ("base", k)
    for k, m in groups.library().items():
        yield k, ("count", m.n, m.law)
    for k, m in links.library().items():
        yield k, ("link", m.d, m.law)
    for key in heat.keys():
        yield heat.label(key), ("heat", key)
    for opt in proj.choices():
        yield proj.label(opt), ("proj", *opt)


@lru_cache(None)
def supplied(r, which):
    what, *args = which
    if what == "base":
        return True
    if what == "count":
        return groups.usable(r, args[0])
    if what == "link":
        return r.i in EUT and links.invert_pair(r, args[0])[-1]
    if what == "heat":
        return r.i not in (4, 5) and heat.can(r, args[0])
    return r.i in EUT and proj.invert(r, *args[:2])["valid"]


def evaluate(r, which, x, t):
    what, *args = which
    if what == "count":
        return groups.edge(r, *args, x, t)
    if what == "link":
        return links.pair(r, *args, x, t)
    if what == "heat":
        return heat.state(r, args[0], x, t)
    if what == "proj":
        return proj.state(r, *args, x, t)
    return proj.parent(r, "mol" if args[0] == "study38" else "sp", x, t)


def contact_x(r, opt):
    if opt[0] == "base":
        return None
    if opt[0] == "link":
        return links.invert_pair(r, opt[1])[0]
    if opt[0] == "proj":
        return proj.invert(r, *opt[1:3])["x"]
    if opt[0] == "heat" and opt[1][0] == "p":
        return links.invert_pair(r, opt[1][1])[0]
    return r.x


@dataclass(frozen=True)
class Single(c.Canonical):
    opt: tuple

    def calc(self, s, a, x, t):
        if (s, a) in CONTACT:
            r = contact(CONTACT[s, a])
            if supplied(r, self.opt):
                return evaluate(r, self.opt, x[0], t).as_derivative()
        return c.Model().state(s, a, x, t)


def numerical(r, key, opt, x, t):
    def f(x, t):
        return evaluate(r, opt, x, t)

    z = f(x, t)
    h = 0.000003
    u = 0.005
    A = f(x - h, t)
    B = f(x + h, t)
    C = f(x, t - u)
    D = f(x, t + u)
    H = z.g - t * (D.g - C.g) / (2 * u)
    cp = (D.enthalpy - C.enthalpy) / (2 * u)
    d = (B.g - A.g) / (2 * h)
    k = (B.grad - A.grad) / (2 * h)
    assert np.isclose(H, z.enthalpy, atol=4.0e-4, rtol=5e-8), (key, r.i, H, z.enthalpy)
    assert np.isclose(cp, z.cp, atol=5.0e-6, rtol=5e-8), (key, r.i, cp, z.cp)
    assert np.isclose(d, z.grad, atol=0.002, rtol=3e-6), (key, r.i, x, d, z.grad)
    assert np.isclose(k, z.hess, atol=0.02, rtol=3e-6), (key, r.i, x, k, z.hess)
    m = Single(opt)
    X = np.array([x, 1 - x])
    u = m.state(r.s[::-1], r.a, X[::-1], t)
    assert abs(u.g - z.g) < 1e-7 and np.allclose(u.mu(X[::-1])[::-1], z.mu(x))
    return dict(
        model=key,
        id=r.i,
        x=x,
        t=t,
        error_H=H - z.enthalpy,
        error_cp=cp - z.cp,
        error_gradient=d - z.grad,
        error_Hessian=k - z.hess,
    )


def guards(pair):
    key, opt = pair
    tests = []
    checks = []
    curves = []
    for j in FEEDS:
        r = contact(j)
        if not supplied(r, opt):
            continue
        e = contact_x(r, opt)
        if e is not None:
            z = evaluate(r, opt, e, r.T)
            p = z.mu(e) / (R * r.T) + np.log([e, 1 - e])
            assert (
                max(abs(p - r.p)) < 1e-8 and abs(drive(r.s, r.a, p, r.T)[0]) < 1.0e-4
            ), (key, r, e)
        for x, t in [
            (0.019, r.T),
            (0.371, r.T + 75.0),
            (0.801, 1231.0),
            (0.984, 1017.0),
        ]:
            tests.append(numerical(r, key, opt, x, t))
        samples = np.r_[1.0e-6, np.linspace(0.005, 0.995, 53), 1 - 1.0e-6]
        grid = np.unique(np.r_[np.linspace(r.T, 1350.0, 5), r.T + 5.0])
        G = []
        support = []
        maxcp = []
        pure = []
        for x in samples:
            for t in grid:
                z = evaluate(r, opt, x, t)
                G.append(1 + x * (1 - x) * z.hess / (R * t))
                maxcp.append(z.cp)
                if e is not None and t == r.T:
                    support.append(R * t * (h(x) - x * r.p[0] - (1 - x) * r.p[1]) + z.g)
            if x in (min(samples), max(samples)):
                pure.append(z.g)

        # Shape diagnostic. Within a branch the slope must follow y-x at a simple upper root.
        def solve(x):
            def top(t):
                q = evaluate(r, opt, x, t)
                mu = np.log([x, 1 - x]) + q.mu(x) / (R * t)
                return drive(r.s, r.a, mu, t)

            f = lambda t: top(t)[0]
            a, b = f(400.0), f(1550.0)
            if not a > 0 > b:
                return None
            t = brentq(f, 400.0, 1550.0)
            z = evaluate(r, opt, x, t)
            p = np.log([x, 1 - x]) + z.mu(x) / (R * t)
            d, s = top(t)
            y = system(r.s, r.a, p, t)[s][1][0]
            slope = (f(t + 0.002) - f(t - 0.002)) / 0.004
            rel = 1 + x * (1 - x) * z.hess / (R * t)
            return dict(
                id=j,
                system=r.key,
                model=key,
                x=x,
                T=t,
                phase=s,
                y=y,
                G=rel,
                slope=slope,
                dTdx=-(y - x) * R * t * rel / (slope * x * (1 - x)),
            )

        seq = [solve(x) for x in np.linspace(0.005, 0.995, 67)]
        g = [v for v in seq if v]
        curves += g
        turns = 0
        switches = 0
        bad = 0
        for a, b in zip(g, g[1:]):
            if a["phase"] != b["phase"]:
                switches += 1
                continue
            if a["dTdx"] * b["dTdx"] < 0:
                turns += 1
            elif (b["T"] - a["T"]) * a["dTdx"] < -1e-6:
                bad += 1
        sp = min(support) if support else np.nan
        checks.append(
            dict(
                model=key,
                id=j,
                system=r.key,
                min_G=min(G),
                max_G=max(G),
                min_Cp=min(maxcp),
                max_Cp=max(maxcp),
                min_support=sp,
                near_pure=max(abs(np.array(pure))),
                miss=len(seq) - len(g),
                low_curve_G=min(v["G"] for v in g),
                slope_max=max(v["slope"] for v in g),
                switches=switches,
                within_turns=turns,
                bad_slope=bad,
                phases=" ".join(sorted(set(t["phase"] for t in g))),
            )
        )
    caloric = c.auxiliary.thermal_data(Single(opt), key)
    for v in caloric:
        s, a = v["system"].split("-")
        j = CONTACT[s, a]
        v["native"] = supplied(contact(j), opt)
    return tests, checks, curves, caloric


def run():
    with Pool(4) as p:
        out = p.map(guards, list(options()), chunksize=1)
    allf = []
    for block, name in zip(zip(*out), ["derivatives", "physical", "curves", "thermal"]):
        z = pd.DataFrame([r for v in block for r in v])
        z.to_csv(OUT / (name + ".csv"), index=False)
        allf.append(z)
    z = allf[1]
    print(z.shape)
    z["reject"] = (
        (z.min_G <= 0)
        | (z.min_support < -1.0e-6)
        | (z.miss > 0)
        | (z.low_curve_G <= 0)
        | (z.slope_max >= 0)
        | (z.bad_slope > 0)
    )
    z["eut"] = z.id.isin(EUT)
    s = (
        z.groupby(["model", "eut"])
        .agg(
            tested=("id", "size"),
            failed=("reject", "sum"),
            min_G=("min_G", "min"),
            low_support=("min_support", "min"),
            max_G=("max_G", "max"),
            max_turns=("within_turns", "max"),
            missed=("miss", "sum"),
            max_slope=("slope_max", "max"),
            low_curve_G=("low_curve_G", "min"),
        )
        .reset_index()
    )
    s.to_csv(OUT / "physical_summary.csv", index=False)
    print(
        s[
            (
                s.model.isin(
                    [
                        "study38",
                        "SP",
                        "mol_rad_S",
                        "cal_rad_S",
                        "group6_H",
                        "pair1_H",
                        "cubic_M",
                    ]
                )
            )
        ]
        .round(4)
        .to_string(index=False)
    )
    t = allf[3]
    v = t[t.native].copy()
    v["absolute"] = abs(v.error)
    m = (
        v.groupby(["model", "series"])
        .agg(
            n=("error", "size"),
            rms=("error", lambda x: np.mean(x**2) ** 0.5),
            peak=("absolute", "max"),
            inside=("inside", "sum"),
        )
        .reset_index()
    )
    m.to_csv(OUT / "thermal_summary.csv", index=False)
    print(
        m[m.model.isin(["study38", "SP", "mol_rad_S", "cal_rad_S"])]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
