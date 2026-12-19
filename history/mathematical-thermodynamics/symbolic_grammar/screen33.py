"""Thermodynamic filters, independent of observed marker temperatures."""

import numpy as np
from grammar33 import (
    SYS,
    IDS,
    MAIN,
    save,
    TREES,
    N,
    factor,
    R,
    GATES,
    PANELS,
    arrays,
)
from stability30 import mesh
from phase_reference import fusion
from competition import branch


def energies(f, ids, t):
    shape = (len(ids),) + np.shape(t)[1:]
    return np.array(
        [
            np.broadcast_to(TREES[j].energy(f, s)[0], shape[1:])
            for j, s in zip(ids, t, strict=True)
        ]
    )


def panel(f):
    return [
        r
        for r in PANELS
        if r[1] == SYS[f] and r[3] == "upper" and r[2] in ("S5", "printed")
    ]


def correction_array(f, x):
    values = {k: factor(f, k, x)[1] for k in GATES}
    return np.stack([values[e.gate] for e in TREES])


def background(x, t, sys):
    m = MAIN.crust(sys).model
    k = len(sys)
    dirs = np.eye(k)[:-1] - np.eye(k)[-1]
    eps = 1.0e-5

    def mu(y):
        return m.build(y).partials(t)[0]

    diff = np.stack(
        [(mu(x + eps * d) - mu(x - eps * d)) / (2 * eps) for d in dirs], axis=-2
    )
    w = np.linalg.inv(np.linalg.cholesky((dirs / x[:, None, :]) @ dirs.T * (R * t)))
    a = w @ diff @ dirs.T @ w.swapaxes(-1, -2)
    return a + np.eye(k - 1), w, m.build(x).bulk(t)[2] + x @ m.cp("SP")


def physical_grid(sys, faces):
    x = np.array([p for s, p in mesh() if s == sys])
    k = ["LNKC".index(i) for i in sys]
    dirs = np.eye(len(k))[:-1] - np.eye(len(k))[-1]
    eps = 1.0e-5

    def build(f):
        def coeff(v):
            ext = np.zeros((len(v), 4))
            ext[:, k] = v
            return correction_array(f, ext)[..., k]

        values = coeff(x)
        jac = (
            np.stack(
                [(coeff(x + eps * d) - coeff(x - eps * d)) / (2 * eps) for d in dirs],
                axis=-2,
            )
            @ dirs.T
        )
        return jac, (values * x).sum(-1)

    tables = {i: build(i) for i in faces}
    for t in (659.15, 732.5, 900.0, 1150.0):
        a, w, c = background(x, t, sys)
        terms = {}
        for i in faces:
            energy = np.array([q.energy(i, t) for q in TREES])
            h, p = tables[i]
            terms[i] = (
                (w @ h @ w.swapaxes(-1, -2)) * energy[:, 0, None, None, None],
                p * energy[:, 2, None],
            )
        yield x, t, a, c, terms


def safety(f):
    floor = np.full(N, np.inf)
    cp = floor.copy()
    for _, t, a, c, terms in physical_grid(SYS[f], [f]):
        h, p = terms[f]
        b = h + a
        assert abs(b - b.swapaxes(-1, -2)).max() < 2.0e-5
        floor = np.minimum(floor, np.linalg.eigvalsh(b)[..., 0].min(1))
        cp = np.minimum(cp, (c + p).min(1))
    return floor, cp


def roots(f, ids, x):
    # x is an array of compositions. Use all model expressions in parallel.
    s = SYS[f]
    y = np.zeros((len(x), 4))
    y[:, IDS[f]] = x
    corr = correction_array(f, y)[ids][..., IDS[f]]
    c = MAIN.crust(s)
    shape = (len(ids), len(x))

    def drives(t):
        e = energies(f, ids, t)
        # The inherited basis broadcasts over composition but uses its own
        # leading dimensions for temperature. Flatten model and point axes.
        u = flat.partials(t.ravel())[0].reshape(*shape, 3) + e[..., None] * corr
        v = (
            u
            + R * t[..., None] * np.log(x)
            + np.stack([fusion(i, t, c.ref)[0] for i in c.model.ids], axis=-1)
        )
        out = []
        for lab in c.phases:
            if len(lab) == 1:
                z = v[..., s.index(lab)]
            elif lab == "LC":
                a = c.standard(t)
                z = (v[..., 0] + v[..., 2]) / 2 + a[2, 0] - (a[0, 0] + a[1, 0]) / 2
            else:
                i, j, kind = {
                    "NL": ("L", "N", "LN"),
                    "KN": ("N", "K", "NK"),
                    "Ks": ("K", "C", "K"),
                    "Cs": ("K", "C", "Cs"),
                }[lab]
                z = v[..., s.index(j)]
                z = z + branch(v[..., s.index(i)] - z, t, kind)[1]
            out.append(z)
        return np.max(out, axis=0)

    flat = c.model.build(np.tile(x, (len(ids), 1)))
    lo = np.full(shape, 550.0)
    hi = np.full(shape, 1360.0)
    good = (drives(lo) > 0) & (drives(hi) < 0)
    for _ in range(30):
        t = (lo + hi) * 0.5
        positive = drives(t) > 0
        lo = np.where(positive, t, lo)
        hi = np.where(positive, hi, t)
    pred = (lo + hi) * 0.5
    return np.where(good, pred, np.nan)


def main():
    records = []
    physical = []
    for f, s in enumerate(SYS):
        print(s, flush=True)
        v, cp = safety(f)
        eligible = (v > 0) & (cp > 0)
        x, y, lab = arrays(panel(f))
        ids = np.flatnonzero(eligible)
        out = np.full((N, len(x), 3), np.nan)
        for batch in np.array_split(ids, max(1, len(ids) // 50)):
            out[batch] = roots(f, batch, x.reshape(-1, 3)).reshape(len(batch), -1, 3)
        for j in range(N):
            ok = np.isfinite(out[j]).all()
            physical.append([s, j, v[j], cp[j], int(eligible[j]), int(ok)])
            if not ok:
                continue
            for i, t in enumerate(out[j]):
                excess = max(0, t.min() - y[i, 2], y[i, 1] - t.max())
                records.append(
                    [
                        s,
                        j,
                        i,
                        lab[i, 0],
                        lab[i, 2],
                        *x[i, 0],
                        y[i, 0],
                        t[0],
                        t[0] - y[i, 0],
                        excess,
                        *t[1:],
                    ]
                )
    save("physics", "system id min_eigen min_Cp stable usable", physical)
    save(
        "predictions",
        "system id row panel cut a b c T predicted residual outside corner1 corner2",
        records,
    )


if __name__ == "__main__":
    main()
