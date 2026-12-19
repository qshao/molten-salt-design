"""Reversible melting heat in the assembled model. No instrument-response fit."""

import numpy as np
from base28 import R, save, read, IN
from phase_reference import fusion
from plane28 import plane
from portion28 import MM, EXACT, trace
from final28 import FAMILIES
from transfer28 import at_tie
from vapor28 import feed


def energetic(c, y, t, x, nl, solid):
    """G,H relative to pure liquids, including the common solid reference."""
    m = c.model
    t = np.atleast_1d(t)
    if c.ss != "solution":
        raise ValueError(c)
    F = np.stack([fusion(i, t, c.ref)[:2] for i in m.ids], axis=-1)
    r = R * t
    mu = []
    ss = []
    for temp in t:
        u, A, num, spill = plane(c, temp)
        assert spill < 0
        mu.append(u)
        ss.append(np.linalg.solve(A.T, y))
    ss = np.array(ss)
    assert ss.min() > 0
    u = np.exp(-18895 / r)
    v = (1 - u) * np.exp(-24770 / r)
    form = 0.5 * (F[1, :, 0] + F[1, :, -1]) - c.standard(t)[2, 1]
    H_s = -F[1] @ y + ss[:, 1] * 18895 * u + ss[:, 2] * 24770 * v + ss[:, 3] * form
    G_s = (np.array(mu) - F[0]) @ y
    # The all-liquid continuation is evaluated at the feed, not at the equilibrium x.
    G_l, H_l = m.build(y).bulk(t)[:2]
    G_l += r * (y @ np.log(y))
    q = m.build(x)
    G, H = q.bulk(t)[:2]
    G += r * np.sum(x * np.log(x), axis=1)
    d, s, heat = c.prepare(x)(t, True)
    idx = [c.phases.index(tag) for tag in ("L", "NL", "KN")]
    A = s[:, idx]
    comp = nl[:, None] * x + np.einsum("tj,tjk->tk", solid, A)
    np.testing.assert_allclose(
        comp, np.broadcast_to(y, comp.shape), rtol=0, atol=2.0e-8
    )
    # Relative to the same standard, G of each solid at its equilibrium composition
    # follows from the liquid partials minus its drive. H follows from the latent heat.
    partial = q.partials(t)[:2]
    partial[0] += r[:, None] * np.log(x)
    result = partial @ y - np.stack(
        [(u[:, idx] * solid).sum(axis=1) for u in (d, heat)]
    )
    g, h = result
    p = 18895 * A[:, 1, 0] * solid[:, 1] + 24770 * A[:, 2, 1] * solid[:, 2]
    independent = nl * H + p - np.sum(F[1] * (y - nl[:, None] * x), axis=1)
    np.testing.assert_allclose(h, independent, atol=0.001, rtol=0)
    # Both alternative phase states are admissible. They can only be higher.
    assert min((G_l - g).min(), (G_s - g).min()) > -0.001
    return np.column_stack((g, h, G_s, H_s, G_l, H_l, h - H_s, H_l - h)) / (y @ MM)


def curves(c, y, low, high):
    lab, z, status = at_tie(c, "light")
    assert status == "ok"
    arr = np.r_[np.arange(np.ceil(z["t"]), 751.0), low, high, 661.55, 658.15, 661.92]
    a, b, start, rows = trace(c, y, arr)
    T = np.asarray(sorted(rows))
    line = np.array([rows[t][2:11] for t in T])
    values = energetic(c, y, T, line[:, 5:], line[:, 0], line[:, 2:5])
    latent = start * (z["amounts"] @ z["latent"]) / (y @ MM)
    assert abs(values[0, -2] - latent) < 0.01 and abs(values[-1, -1]) < 0.01
    # Excess over the pure-liquid sensible heat. Temperature spacing is irregular.
    dh = np.diff(values[:, 1]) / np.diff(T)
    total = dh + y @ c.model.cp(c.ref) / (y @ MM)
    assert total.min() > 0
    km = np.argmax(dh)
    raw = []
    for i, t in enumerate(T):
        raw.append(
            [
                t,
                rows[t][1],
                *line[i, :2],
                *values[i],
                *(["", ""] if not i else [dh[i - 1], total[i - 1]]),
            ]
        )

    def at(t, j):
        if t <= a:
            if j == -2:
                return 0.0
            return np.nan
        if t >= b:
            if j == -1:
                return 0.0
            return np.nan
        return values[np.where(T == t)[0][0], j]

    cumulative = values[-1, 1] - values[0, 1] + latent
    return [
        a,
        b,
        start,
        latent,
        low,
        at(low, -2),
        high,
        at(high, -1),
        cumulative,
        latent / cumulative,
        T[km],
        T[km + 1],
        total[km],
        total.min(),
    ], raw


def main():
    scores = []
    detail = []
    for name in ("trace", "off", "double", "contrast", "compound", "standards", "pair"):
        c = FAMILIES[name].crust("LNKC")
        for tag, y, lo, hi in [
            ("INL", EXACT, 651.75, 726.05),
            ("S6", feed(0.10), 663.3, 729.5),
        ]:
            a, b = curves(c, y, lo, hi)
            scores.append([name, tag, *a])
            detail.extend([name, tag, *r] for r in b)
    save(
        "melt_heat",
        "model batch first last ratio latent low excess_at_low high deficit_at_high integrated latent_fraction peak_a peak_b peak_cp min_cp",
        scores,
    )
    save(
        "melt_curve",
        "model batch T solids mole mass G H Gs Hs Gl Hl early tail delta_cp cp",
        detail,
    )
    v = read("inl", IN)
    p = read("inl_peaks", IN)
    points = []
    for label, field in (("370", "onset"), ("420", "endset")):
        q = [r for r in p if r["low"] == label]
        for line, obs in zip(q, v[1:], strict=True):
            assert line["rate"] == obs["rate"]
            points.append(
                [
                    field,
                    line["rate"],
                    float(obs[field]) + 273.15,
                    float(line["center"]) + 273.15,
                    float(line["center"]) - float(obs[field]),
                ]
            )
    save("dsc_events", "boundary rate measured peak separation", points)


if __name__ == "__main__":
    main()
