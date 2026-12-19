"""A literal active phase test of a revised chloride assemblage, with common liquids."""

from lc import c, np, pd, F, mu, pixel, amounts, terminal, MODELS, OUT, brentq, R
from dataclasses import dataclass, asdict
from edge_screen import stats
from edge_contact import sol
from itertools import product
from multiprocessing import Pool
from functools import lru_cache


@dataclass(frozen=True)
class Record:
    name: str
    E: float = 606.0
    P: float = 630.0
    U: float = 632.0
    H: float = 647.0
    q: float = pixel(477)
    p: float = pixel(466)
    split: bool = False


def configs():
    yield Record("base")
    yield Record("central", q=pixel(478), p=pixel(468))
    for i in [-6, -3, 3, 6]:
        yield Record("shift" + str(i), q=pixel(477 + i))
    # Historical upper and lower peritectic choices. The reported .50 is a degenerate limit.
    for T, q in [(624.15, 0.50), (625.15, 0.515), (627.15, 0.535)]:
        for E in [579.15, 596.15, 605.15]:
            yield Record(f"old_{T}_{E}", E=E, P=T, q=q, H=655.15)
    for d in (0, 1, 2, 3, 4, 5, -3):
        yield Record("split" + str(d), q=pixel(477 - d), p=pixel(466 + d), split=True)
    for dt in [1.0, 3.0, 4.0, 5.0, 6.0, 7.0]:
        yield Record("gap" + str(dt), U=630.0 + dt, split=True)
    yield Record("central_split", q=pixel(478), p=pixel(468), split=True)


def line(T1, G1, T2, G2, y):
    b = (G2 - G1) / (T2 - T1)
    return (G1 - b * T1, b, y)


def construct(k, z):
    xh = terminal(k, z.H, "C")
    xe = terminal(k, z.E, "L")
    y = 0.4
    g = lambda t, x: F(k, t, x, y)
    HH = g(z.H, xh)
    PP = g(z.P, z.q)
    ed = F(k, z.E, xe, 0.5)
    pd0 = F(k, z.P, z.q, 0.5)
    phases = dict(X=line(z.E, ed, z.P, pd0, 0.5))
    events = [(z.E, xe, "XL"), (z.P, z.q, "AX"), (z.H, xh, "CA")]
    latent = 0.0
    if z.split:
        UU = g(z.U, z.p)
        phases["A"] = line(z.P, PP, z.U, UU, y)
        phases["B"] = line(z.U, UU, z.H, HH, y)
        latent = phases["B"][0] - phases["A"][0]
        events[-1] = (z.H, xh, "CB")
        events.insert(-1, (z.U, z.p, "AB"))
    else:
        phases["A"] = line(z.P, PP, z.H, HH, y)
    return phases, events, latent


def pressure(phases, s, M, t):
    d = c.ps.drives(s, "Cl", M, t)
    if phases is None:
        return d
    del d["LC"]
    for lab, (a, b, y) in phases.items():
        d[lab] = y * M[s.index("L")] + (1 - y) * M[s.index("C")] - (a + b * t)
    return d


def values(k, phases, s, x, t):
    M = mu(k, t, x) if s == "LC" else MODELS[k](s, "Cl", np.asarray(x), t)
    return pressure(phases, s, M, t)


def test(k, z):
    phases, events, latent = construct(k, z)
    details = []
    compatible = True
    slopes = True
    for T, x, names in events:
        d = values(k, phases, "LC", x, T)
        assert max(abs(d[i]) for i in names) < 1e-7
        ok = max(d.values()) < 1.0e-6
        compatible &= ok
        H1 = values(k, phases, "LC", x, T - 0.01)
        H2 = values(k, phases, "LC", x, T + 0.01)
        heat = {
            i: (H1[i] / (T - 0.01) - H2[i] / (T + 0.01)) * T * T / 0.02 for i in names
        }
        slopes &= min(heat.values()) > 0
        details.append(
            dict(
                model=k,
                name=z.name,
                t=T,
                x=x,
                names=names,
                valid=ok,
                competitor=max(v for i, v in d.items() if i not in names),
                worst=max(d, key=d.get),
                minheat=min(heat.values()),
                maxheat=max(heat.values()),
            )
        )
    x0 = events[0][1]
    x3 = events[-1][1]
    ordering = (
        x0 > z.q > 0.5
        and 0.4 < x3 < (z.p if z.split else z.q)
        and (not z.split or z.q > z.p)
    )
    valid = bool(ordering and compatible and slopes and (not z.split or latent > 0))
    rec = dict(
        model=k,
        **asdict(z),
        latent=latent,
        xe=x0,
        xh=x3,
        lever_e=(x0 - 0.5) / 0.5,
        lever_h=0.4 / x3,
        lever_p=0.1 / (z.q - 0.4),
        order=ordering,
        contacts=compatible,
        slopes=slopes,
        valid=valid,
        **{
            lab + col: d[j]
            for lab, d in phases.items()
            for j, col in enumerate(("a", "b", "y"))
        },
    )
    return phases, rec, details


def forecast(k, phases, s, x):
    def v(t):
        d = values(k, phases, s, x, t)
        return max((v, w) for w, v in d.items())

    # All final crossings. Some literal trial solids may be grossly unphysical.
    samp = np.arange(400.0, 1551.0, 10.0)
    dr = np.array([v(t)[0] for t in samp])
    ids = np.nonzero((dr[:-1] >= 0) & (dr[1:] < 0))[0]
    if dr[-1] >= 0 or not len(ids):
        return (np.nan, "?", 0, np.nan, np.nan)
    j = ids[-1]
    t = brentq(lambda u: v(u)[0], samp[j], samp[j + 1])
    return (t, v(t)[1], len(ids), dr[0], (v(t + 0.005)[0] - v(t - 0.005)[0]) / 0.01)


LC = [i for i in c.IDS if c.DATA[i].a == "Cl" and set("LC") <= set(c.DATA[i].s)]


def run(args):
    k, z = args
    if z is None:
        phases, rec, details = None, None, []
    else:
        phases, rec, details = test(k, z)
    rows = []
    scan = []
    label = z.name if z else "common"
    # Keep the raw temperatures of failed assemblages visible
    for i in LC:
        q = c.DATA[i]
        x = q.x[0] if q.s == "LC" else q.x
        t, name, n, d, slope = forecast(k, phases, q.s, x)
        rows.append(
            dict(
                model=k,
                name=label,
                id=i,
                system=q.s,
                xL=q.x[0],
                obs=q.t,
                pred=t,
                phase=name,
                crossings=n,
                d400=d,
                slope=slope,
                error=t - q.t,
            )
        )
    if label in ("common", "base", "split0", "split4", "central", "central_split") or (
        rec and rec["valid"]
    ):
        tests = np.linspace(0.01, 0.99, 99)
        if z:
            tests = np.unique(
                np.r_[
                    tests,
                    *[a["x"] + b for a in details for b in [-0.0001, 0.0, 0.0001]],
                ]
            )
        for x in tests:
            t, name, n, d, slope = forecast(k, phases, "LC", x)
            scan.append(
                dict(
                    model=k,
                    name=label,
                    x=x,
                    pred=t,
                    phase=name,
                    crossings=n,
                    d400=d,
                    slope=slope,
                )
            )
    return rec, details, rows, scan


def main():
    with Pool(3) as pool:
        results = pool.map(run, product(MODELS, [None, *configs()]))
    f = pd.DataFrame([r[0] for r in results if r[0]])
    f.to_csv(OUT / "solid_inputs.csv", index=False)
    print(f.groupby(["model", "split"])[["valid", "order", "contacts", "slopes"]].sum())
    for i, name in enumerate(["contact_points", "solid_predictions", "solid_curve"], 1):
        a = pd.DataFrame([v for r in results for v in r[i]])
        a.to_csv(OUT / (name + ".csv"), index=False)
        if i == 2:
            score(a, f)


def score(a, f):
    agg = []
    ctrl = c.errors(OUT.parent / "transfer" / "bridge")
    for (k, name), g in a.groupby(["model", "name"]):
        valid = name == "common" or f[(f.model == k) & (f.name == name)].valid.item()
        e = dict(zip(g.id, g.error))
        if not all(np.isfinite(list(e.values()))):
            continue
        if name == "common":
            assert max(abs(v - ctrl[k][i]) for i, v in e.items()) < 1.0e-5
        for panel, ids in [
            ("all", c.IDS),
            ("binary", [8, *range(168, 193)]),
            ("markers", range(168, 193)),
            ("descendants", [17, 519]),
            ("middle", [178, 179, 180, 181, 182]),
        ]:
            values0 = {i: e.get(i, ctrl[k][i]) for i in ids}
            agg.append(
                dict(
                    parent=k,
                    setup=valid,
                    **stats(values0, name, ctrl["study38"], panel),
                )
            )
    a = pd.DataFrame(agg)
    a.to_csv(OUT / "solid_scores.csv", index=False)
    print(
        a[
            a.model.isin(["common", "base", "split0", "split4"])
            & a.panel.isin(["markers", "binary"])
        ][["parent", "model", "setup", "panel", "n", "rms_K", "peak_K", "below10"]]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
