"""Reference-free composition checks against pre-existing semigrand summaries.

No coefficients are inferred. The same-temperature differences eliminate
unknown linear pure-state contributions, including kinetic terms in mean E.
"""

import numpy as np
from base27 import INPUTS, R, CENTRAL, save
from environment import ANCHOR_ADD, ANCHOR
from population import FIXED
from model import state, motif
from evaluate import drives

SOURCE = np.genfromtxt(INPUTS / "responses.csv", names=True, delimiter=",")
D = np.array([[1.0, 0], [0, 1], [-1, -1]])
V = np.array([[1.0, 0], [0, 1], [1, -1]])
DIR = ("LiK", "NaK", "LiNa")
MODELS = ("ideal", "fixed", "mixed", "add", "no_motif")
TGRID = range(800, 1301, 100)


def select(t, cut=0.02, stable=False):
    z = SOURCE[SOURCE["K"] == t]
    x = np.column_stack((z["x"], z["y"], 1 - z["x"] - z["y"]))
    use = (x.min(axis=1) >= cut) & np.isfinite(z["Cproj"])
    if stable:
        use &= np.max(drives(x.clip(0, 1), float(t), CENTRAL, ANCHOR_ADD), axis=1) <= 0
    return z[use], x[use]


def signed(a):
    return [np.mean(a), np.sqrt(np.mean(a**2)), np.median(abs(a)), np.max(abs(a))]


def positive(a):
    return [np.median(a), np.mean(a), np.percentile(a, 90), np.max(a)]


def prediction(name, x, t):
    from cages import Gate, corrected, result

    gate = None
    if isinstance(name, tuple):
        gate, name = name
        assert isinstance(gate, Gate)
    base = {
        "ideal": FIXED,
        "fixed": FIXED,
        "mixed": ANCHOR,
        "add": ANCHOR_ADD,
        "no_motif": ANCHOR_ADD,
    }.get(name, ANCHOR_ADD)
    a = state(x, t, base)
    if gate is not None:
        a.h, a.cp, a.xx = corrected(x, t, gate)
        a.mu = result(x, t, gate)[1]

        # Gibbs-Helmholtz composition derivative by 4th-order stencil
        def reduced(s):
            return result(x, s, gate)[1] / s

        dt = 0.2
        a.partial_h = -(t * t / (12 * dt)) * (
            reduced(t - 2 * dt)
            - 8 * reduced(t - dt)
            + 8 * reduced(t + dt)
            - reduced(t + 2 * dt)
        )
    if name == "ideal":
        a.mu *= 0
        a.partial_h *= 0
        a.xx *= 0
        a.cp *= 0
        a.h *= 0
    if name not in MODELS:
        from thermal_motif import term, weight

        _, dm, m = motif(x, t)
        w, d, _ = weight(t, name)
        a.mu += (w - 1.0) * dm
        a.xx += (w - 1.0) * m
        _, _, h, c = term(x, t, name)
        a.h += h
        a.partial_h -= d * dm
        a.cp += c
    if name == "no_motif":
        _, mu, m = motif(x, t)
        a.mu -= mu
        a.xx -= m
    # x=(Li,Na,K). Hessian on simplex in Li,Na coordinates, K the reference.
    idg = D.T @ (np.eye(3) / x[:, None, :]) @ D
    g = D.T @ a.xx @ D / (R * t) + idg
    mu = (a.mu + R * t * np.log(x)) @ D
    h = a.h
    return g, mu, h, a.partial_h @ D, a.cp, idg


def observed(z):
    mu = np.column_stack((z["muLi"], z["muNa"]))
    xi = np.column_stack([z[k] for k in ["Xi_xx", "Xi_xy", "Xi_xy", "Xi_yy"]]).reshape(
        -1, 2, 2
    )
    C = np.zeros((len(z), 3, 3))
    for (i, j), s in zip(
        zip(*np.triu_indices(3)), ("Cee", "Cex", "Cey", "Cxx", "Cxy", "Cyy")
    ):
        C[:, i, j] = C[:, j, i] = z[s]
    he = np.column_stack((z["Ex"], z["Ey"]))
    return np.linalg.inv(xi), mu, z["E"], he, z["Cproj"], C


def directional(g):
    return np.einsum("ai,nij,aj->na", V, g, V)


def whiten(m, e):
    chol = np.linalg.cholesky(e)
    a = np.linalg.solve(chol, m)
    b = np.linalg.solve(chol, a.swapaxes(-1, -2))
    return np.linalg.eigvalsh(b)


def same_T(z, x, t, name):
    calc, mu, h, dh, c, ideal = prediction(name, x, float(t))
    obs, mu0, h0, dh0, c0, cov = observed(z)
    xx = directional(calc) / directional(ideal)
    ref = directional(obs) / directional(ideal)
    eig = whiten(calc, obs)
    q = (mu - mu0) @ V.T
    # Same-temperature pairwise chemical-potential differences cancel any
    # constant origin. No fitting of temperature-dependent pure standards.
    i, j = np.triu_indices(len(z), 1)
    pair = q[i] - q[j]
    hpair = (dh - dh0) @ V.T
    delta = hpair[i] - hpair[j]
    # Propagate uncertainties of sampled compositions only. The imposed
    # chemical potentials are fixed, and different states treated independently.
    key = V @ calc * (R * t)
    mvar = np.einsum("nai,nij,naj->na", key, cov[:, 1:, 1:], key)
    pair_u = np.sqrt(mvar[i] + mvar[j])
    # Isothermal Bregman contrasts (directional integral of curvature).
    d = x[i, :2] - x[j, :2]
    bet = np.sum((mu0[i] - mu0[j]) * d, axis=1)
    diff = np.sum((mu[i] - mu[j]) * d, axis=1)
    norm = R * t * np.sum((x[i] - x[j]) * np.log(x[i] / x[j]), axis=1)
    far = np.sum(abs(x[i] - x[j]), axis=1) >= 0.5
    return dict(
        h=h,
        c=c,
        h0=h0,
        c0=c0,
        dh=dh,
        cov=cov,
        xx=xx,
        ref=ref,
        eig=eig,
        pair=pair,
        delta=delta,
        pair_u=pair_u,
        ij=(i, j),
        bet=bet,
        diff=diff,
        norm=norm,
        far=far,
    )


def energy_chords(z, x, d):
    # The three most endmember-rich states define a triangle. Only use strict
    # interior compositions. At 800-1100 K these undercooled references may
    # be poor controls. Keep the high-temperature subsets separate.
    v = np.argmax(x, axis=0)
    if len(np.unique(v)) != 3:
        return
    lam = x @ np.linalg.inv(x[v])
    B = np.eye(len(x)) - lam @ np.eye(len(x))[v]
    use = np.min(lam, axis=1) > 1.0e-9
    if not use.any():
        return
    jump = B @ d["h0"]
    est = B @ d["h"]
    cp = B @ d["c0"]
    heat = B @ d["c"]
    # Residual of B @ (h_model - E). B also depends on sampled x. Account
    # for moving vertices by subtracting the affine interpolant gradient.
    line = np.linalg.solve(x[v], (d["h"] - d["h0"])[v])
    jac = np.column_stack((-np.ones(len(z)), d["dh"] - line @ D))
    var = np.einsum("ni,nij,nj->n", jac, d["cov"], jac)
    assert min(var) >= 0
    u = np.sqrt(B**2 @ var)
    return v, use, jump, est, cp, heat, u


def tag(q):
    return f"{int(q['file_'])}/{int(q['id'])}"


def main():
    rows = []
    summary = []
    chords = []
    hs = []
    tails = []
    diagnostics = []
    for t in TGRID:
        for label, cut, stable in [
            ("all", 0.02, False),
            ("stable", 0.02, True),
            ("broad", 0.01, False),
            ("core", 0.05, False),
        ]:
            z, x = select(t, cut, stable)
            if len(z) < 2:
                continue
            for name in MODELS:
                d = same_T(z, x, t, name)
                err = d["xx"] - d["ref"]
                prefix = [t, label, name, len(z)]
                mask = d["far"]
                if mask.any():
                    a, b, s = [d[k][mask] for k in ("bet", "diff", "norm")]
                    diagnostics.append(
                        [
                            *prefix,
                            len(a),
                            min(a),
                            min(b),
                            sum(a <= 0),
                            *signed((b - a) / s),
                            *positive(abs(np.log(d["eig"])).max(axis=1)),
                        ]
                    )
                for k, labeld in enumerate(DIR):
                    p = d["pair"][:, k]
                    r = err[:, k]
                    i, j = [v[np.argmax(abs(p))] for v in d["ij"]]
                    summary.append(
                        [
                            *prefix,
                            labeld,
                            np.mean(d["ref"][:, k]),
                            np.mean(d["xx"][:, k]),
                            *signed(r),
                            *signed(p)[1:],
                            np.median(d["pair_u"][:, k]),
                            *signed(d["delta"][:, k])[1:],
                        ]
                    )
                    tails.append(
                        [
                            *prefix,
                            labeld,
                            tag(z[abs(r).argmax()]),
                            r[abs(r).argmax()],
                            tag(z[i]),
                            tag(z[j]),
                            p[abs(p).argmax()],
                        ]
                    )
                if label == "all":
                    for i, u in enumerate(z):
                        rows.append(
                            [
                                t,
                                name,
                                tag(u),
                                *x[i],
                                *d["ref"][i],
                                *d["xx"][i],
                                *d["eig"][i],
                                d["c0"][i],
                                d["c"][i],
                            ]
                        )
                con = energy_chords(z, x, d)
                if con is None:
                    continue
                v, use, h0, h, c0, c, u = con
                dh = (h - h0)[use]
                dc = (c - c0)[use]
                refs = [tag(z[k]) for k in v]
                hs.append(
                    [
                        *prefix,
                        *refs,
                        len(dh),
                        *signed(dh),
                        np.median(u[use]),
                        *signed(dc),
                        min(c0[use]),
                        max(c0[use]),
                        min(c[use]),
                        max(c[use]),
                    ]
                )
                if label in ("all", "stable") and name in ("add", "fixed"):
                    for i in np.where(use)[0]:
                        chords.append(
                            [
                                t,
                                label,
                                name,
                                tag(z[i]),
                                *x[i],
                                h0[i],
                                h[i],
                                h[i] - h0[i],
                                u[i],
                                c0[i],
                                c[i],
                                c[i] - c0[i],
                            ]
                        )
    base = "T sample law states "
    save(
        "semigrand",
        "T law id Li Na K ref_LiK ref_NaK ref_LiNa pred_LiK pred_NaK pred_LiNa eig_lo eig_hi energy_proj Cp_excess",
        rows,
    )
    save(
        "semigrand_scores",
        base
        + "direction ref_mean pred_mean bias rms med_abs max rms_mu med_mu max_mu med_u_mu rms_h_mu med_h_mu max_h_mu",
        summary,
    )
    save("semigrand_tail", base + "direction id error i j mu_error", tails)
    save(
        "liquid_secants",
        base
        + "pairs min_ref min_pred ref_negative bias rms med_abs max eig_log_med eig_log_avg eig_log_p90 eig_log_max",
        diagnostics,
    )
    save(
        "chords",
        "T sample law id Li Na K H_ref H_pred error_H u_H C_ref C_pred error_C",
        chords,
    )
    save(
        "chord_scores",
        base
        + "Li_vertex Na_vertex K_vertex n H_bias H_rms H_med H_max H_med_u C_bias C_rms C_med C_max C_ref_min C_ref_max C_pred_min C_pred_max",
        hs,
    )


if __name__ == "__main__":
    main()
