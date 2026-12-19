"""Locked source groups, archived scenario pairs and larger phase predictions."""

from dataclasses import replace
from itertools import product
import numpy as np
from base28 import R, save, read, metrics
from base27 import PARAMS, CENTER, IDS, data
from path28 import Family, fields
from transfer28 import at_tie, score_at, START
from competition import highest
from isolated28 import K4, controls
from host28 import groups, DROP, ASSAY
from vapor28 import feed, U, T, pure, P, W, compare
from quaternary import four
from panels28 import pixels, arrays, evaluate
from grids28 import screen
from plane28 import T3, T4, cost, stress, excess

GATES = ["fixed", "trace", "dipole"]
TERM = "large:optical:6"
MAIN = Family("trace")
N = len(IDS)
PANELS = list(pixels())


def batch(q, k):
    c = q.crust(k)
    m = replace(c.model, par=tuple(p.ravel() for p in PARAMS))
    return replace(c, model=m)


def tie(q, k):
    """Simultaneous equilibrium roots for 441 fixed parameter vectors.

    Use a tangent-plane Newton iteration with the full matrix of derivatives.
    The starting iterate is the solution with the center parameters.
    """
    central = q.crust(k)
    c = batch(q, k)
    labels, z, status = at_tie(central, START[k][0][0])
    assert status == "ok" and z["kind"] == "eutectic"
    idx = [c.phases.index(p) for p in labels]
    m = c.model
    n = len(k)
    x = np.tile(z["x"], (N, 1))
    t = np.full(N, z["t"])
    v = np.eye(n)[:-1] - np.eye(n)[-1]
    for _ in range(8):
        d, s, h = c.prepare(x)(t, True)
        a = d[:, idx]
        if np.max(abs(a)) < 5.0e-7:
            break
        b = m.build(x, True)
        hess = (
            np.einsum("i...,i...kl->...kl", fields(m, t)[0], b.hess)
            + b.chain.calc(t)[2]
        )
        hess += R * t[:, None, None] * np.eye(n) / x[:, None, :]
        dx = (s[:, idx] - x[:, None, :]) @ hess @ v.T
        dt = (a - h[:, idx]) / t[:, None]
        delta = np.linalg.solve(
            np.concatenate((dx, dt[..., None]), axis=-1), -a[..., None]
        )[..., 0]
        x += delta[:, :-1] @ v
        t += delta[:, -1]
    assert abs(a).max() < 5.0e-7 and d.max() < 5.0e-7
    amt = np.linalg.solve(s[:, idx].swapaxes(1, 2), x[..., None])[..., 0]
    assert amt.min() > 0.0
    np.testing.assert_allclose(t[CENTER], z["t"], atol=1.0e-7, rtol=0.0)
    return x, t, (amt * h[:, idx]).sum(axis=-1), np.max(abs(a), axis=-1)


def host(q):
    m = q.crust("LNK").model
    a = replace(m, par=PARAMS)

    def edge(x):
        return np.stack((x, np.zeros_like(x), 1 - x), axis=-1)

    def h(x, t):
        return a.build(edge(x)).bulk(t)[1]

    native = []
    blocks = []
    for t, (x, y, w) in data().items():
        e = h(x, float(t)) - y
        native.append(e)
        blocks.append(e / w)
    v, lo, hi, y, w = np.array(DROP).T
    sec = (h(v, hi) - h(v, lo)) / (hi - lo)
    blocks.append((sec + edge(v) @ m.cp("SP") - y) / w)
    x, t, f, res = tie(q, "LNK")
    c = batch(q, "LNK")
    high = highest(
        c.prepare(np.tile(ASSAY, (N, 1))), lo=np.full(N, 600.0), hi=np.full(N, 900.0)
    )[0]
    blocks.extend([((high - 749.05) / 2.1)[:, None], ((f - 18180.0) / 630.0)[:, None]])
    z = np.column_stack(blocks)
    np.testing.assert_allclose(
        z[CENTER], [(u - y) / w for _, _, y, u, w in groups(q, "kohler")], atol=5.0e-7
    )
    gmax = np.max(np.stack([np.mean(b * b, axis=-1) ** 0.5 for b in blocks]), axis=0)
    j = np.column_stack(native)
    v = np.sort(abs(z), axis=1)[:, ::-1]
    safe = (gmax <= 1) & (v[:, 0] <= 2) & (v[:, 1] <= 1.5)
    return np.column_stack(
        (
            np.mean(z * z, axis=1) ** 0.5,
            v[:, 0],
            v[:, 1],
            v[:, :3].mean(axis=1),
            gmax,
            (v > 1).sum(axis=1),
            (v > 1.5).sum(axis=1),
            (v > 2).sum(axis=1),
            safe.astype(int),
            np.mean(j * j, axis=1) ** 0.5,
            abs(j).max(axis=1),
            x,
            t,
            f,
            high,
            res,
        )
    ), z


def phase(q):
    x, t, h, res = tie(q, "LNKC")
    c = batch(q, "LNKC")
    y = np.tile(feed(0.10), (N, 1))
    hot = highest(c.prepare(y), lo=np.full(N, 650.0), hi=np.full(N, 820.0))[0]
    y = np.tile(feed(U), (N, 1))
    mu = c.model.build(y).partials(np.full(N, T))[0, :, -1]
    a, b = pure(T)
    z = U * np.exp(mu / (R * T))
    p = a * z + 2 * b * z * z
    np.testing.assert_allclose(
        p[CENTER], compare(q.crust("LNKC").model)[-5], atol=1.0e-9
    )
    return np.column_stack((x, t, h, hot, mu, p, res))


def block(q, k):
    rows = [
        r
        for r in PANELS
        if r[1] == k and r[3] == "upper" and r[2] == ("S5" if k == "LNC" else "printed")
    ]
    x, y, lab = arrays(rows)
    t, ph, e, p = evaluate(q.crust(k), x, y, lab)
    return list(e)


def controls4(q):
    a = []
    for k in K4[:-1]:
        lines = score_at(q.crust(k))
        a.extend([v[3] for v in lines if v[0]["event"] != "cooling"])
    b = sum((block(q, k) for k in ["LNC", "LKC", "NKC"]), [])
    c = q.crust("LK")
    x, t = next((x, t) for k, n, x, t in controls() if k == "LK")
    y = highest(c.prepare(np.stack((x, 1 - x), axis=1)))[0]
    _, z, status = at_tie(q.crust("LKC"), "light")
    return [
        *metrics(y - t)[::4],
        *metrics(a)[::4],
        *metrics(b)[::4],
        z["t"] if status == "ok" else np.nan,
    ]


def variants():
    for size in ("bridge", "common", "linear", "compact"):
        for scope, gate in product(("bath", "pair"), GATES):
            yield Family(
                gate,
                size=size,
                host=size in ("common", "bridge"),
                gate=gate,
                scope=scope,
            )
    for r in [
        "off",
        "born",
        "large:optical:shell",
        "large:born:6",
        "all:born:4",
        "large:optical:4",
        "large:optical:soft",
    ]:
        yield Family("trace", response=r)
    for ref, mid in [
        ("SP", "D"),
        ("D", "D"),
        ("D", "D_match"),
        ("SP", "D_match"),
        ("SP", "PS"),
    ]:
        yield Family("trace", reference=ref, middle=mid)


def run():
    hrows = []
    scores = []
    sensitivity = []
    shape = []
    calls = []
    for q in variants():
        c = q.crust("LNKC")
        code = [
            q.size,
            q.scope,
            q.gate,
            q.response,
            q.reference,
            q.middle,
            c.model.count,
        ]
        r, a, b = four(q, "kohler")
        host_values = list(groups(q, "kohler"))
        groups1 = {}
        for group, x, y, u, w in host_values:
            z = (u - y) / w
            groups1.setdefault(group, []).append(z)
            hrows.append(code + [group, x, y, u, w, u - y, z])
        v = np.concatenate(list(groups1.values()))
        u = max(metrics(z)[0] for z in groups1.values())
        e = np.sort(abs(v))[::-1]
        f = cost(c, T4)
        g = stress(c, T4 - 2.4, T3, 25000.0)
        inc = excess(c.model, T4 - 2.4, np.array([g[2]]))[1][0]
        scores.append(
            code
            + [
                metrics(v)[0],
                e[0],
                e[1],
                u,
                v[-2],
                v[-1],
                *controls4(q),
                r[5],
                r[6],
                r[13],
                r[15],
                r[-3],
                r[-2],
                f[0],
                min(f[4]),
                g[3],
                inc,
            ]
        )
        if q == MAIN:
            for row in a:
                calls.append(row[5:])
        if q.response != TERM or q.reference != "SP" or q.middle != "carry":
            continue
        h, raw = host(q)
        f = phase(q)
        for i, ((row_id, k), u, y) in enumerate(zip(IDS, h, f, strict=True)):
            sensitivity.append(code + [row_id, k, *u, *y])
        for k in ("LNK", "LKC", "LNKC") if q.size in ("common", "bridge") else ["LNKC"]:
            shape.append(code + [k, *screen(q.crust(k))])
    key = "size scope gate response ref middle count "
    save("path_host", key + "group xLi y pred width error z", hrows)
    save(
        "path_compare",
        key
        + "host_rms host_max second group_peak assay_z latent_z LK_rms LK_peak small_rms small_peak panels_rms panels_peak ternary status onset high10 high_z p zP plane3 plane4 needed increment",
        scores,
    )
    save(
        "path_grid",
        key
        + "i j rms peak second top3 group_peak one one_half two pass J_rms J_peak Li Na K tie fusion assay residual Li4 Na4 K4 Cs4 onset H4 hot10 mu p residual4",
        sensitivity,
    )
    save(
        "path_shape",
        key
        + "sys n mesh missing multi max_changes Cp_min kmin T a b c d exposed_K T_ex ea eb ec ed boundary_K unstable T_min T_max latent_min reversed bottom top",
        shape,
    )
    save(
        "path_events",
        "xCs S6_low low delta upper phase L min_amount melt_fraction first_lost",
        calls,
    )
    summary()


def summary():
    a = read("path_grid")
    groups = {}
    for row in a:
        groups.setdefault(tuple(row[k] for k in ("size", "scope", "gate")), []).append(
            row
        )
    b = []
    for k, rows in groups.items():
        assert len(rows) == 441

        def z(name):
            return np.array([float(row[name]) for row in rows])

        p = abs(z("p") - P) <= W
        v = abs(z("hot10") - 729.5) <= 3.0
        good = z("pass") == 1.0
        b.append(
            [
                *k,
                z("rms").max(),
                z("peak").max(),
                z("group_peak").max(),
                sum(z("second") > 1.5),
                sum(good),
                sum(p),
                sum(v),
                sum(p & v & good),
                *[
                    v
                    for name in ("onset", "hot10", "p", "fusion", "assay")
                    for v in (z(name).min(), z(name).max())
                ],
                z("residual").max(),
                z("residual4").max(),
            ]
        )
    save(
        "path_sensitivity",
        "size scope gate rms_max peak_max group_max repeat host_pass P_pass hot_pass three_pass onset_min onset_max hot_min hot_max P_min P_max latent_min latent_max assay_min assay_max max_res3 max_res4",
        b,
    )


if __name__ == "__main__":
    run()
