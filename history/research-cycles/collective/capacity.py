"""Conditional drive and derivative tests, no liquid parameter fitting."""

import numpy as np
from scipy.special import expit, logit, rel_entr
from analyse import write, ps, brentq
from loops import R, DATA, energy, ORDER, Derivative, tangent
from response import contrast
from itertools import combinations

parent = ps.controls()["study38"]
U = DATA[751].t - 10
L = DATA[15].t + 10
X, Y = [np.array(DATA[i].x) for i in (15, 751)]


def raw(x, t, e, q):
    rt = R * t
    lam = brentq(
        lambda field_value: x @ expit((field_value - e) / rt) - q,
        e.min() + rt * logit(q) - 1,
        e.max() + rt * logit(q) + 1,
    )
    p = expit((lam - e) / rt)
    w = x * p * (1 - p)
    kl = rel_entr(p, q) + rel_entr(1 - p, 1 - q)
    v = rt * kl + (p - q) * (e - lam + rt * logit(q))
    h = rt * np.outer(p, p) / w.sum()
    cp = w @ (e - w @ e / w.sum()) ** 2 / (R * t * t)
    state = Derivative(x @ v, v, h, x @ ((p - q) * e), cp)
    assert max(state.mu(x)) < 1e-7
    assert abs(x @ p - q) < 1e-11
    return state


def field(s, a):
    d, pol = energy(ORDER, a, "pol")
    ix = [ORDER.index(i) for i in s]
    return d[ix], (pol[:, -1] - pol[:, 0])[ix]


def slots(x, t, d, e, q, project):
    z = raw(x, t, e, q)
    if not project:
        return z
    # Same binary extension as cycle 12, now with two fixed site preferences.
    eye = np.eye(len(x))
    for i, j in combinations(range(len(x)), 2):
        left = (d - d[j]) ** 2
        denom = left + (d - d[i]) ** 2
        a = np.divide(left, denom, out=np.full_like(d, 0.5), where=denom > 0)
        a[i], a[j] = 1, 0
        u = x @ a
        if u <= 0 or u >= 1:
            raise ValueError("Use the occupied face for a pure endpoint")
        b = raw(np.array([u, 1 - u]), t, e[[i, j]], q)
        f = u * (1 - u)
        r = b.g / f
        dr = (b.v[0] - b.v[1] - (1 - 2 * u) * r) / f
        d2r = (b.h[0, 0] + b.h[1, 1] - 2 * b.h[0, 1] + 2 * r - 2 * (1 - 2 * u) * dr) / f
        y = x[i] * x[j]
        g = eye[i] * x[j] + eye[j] * x[i]
        h = (
            r * (np.outer(eye[i], eye[j]) + np.outer(eye[j], eye[i]))
            + dr * (np.outer(g, a) + np.outer(a, g))
            + y * d2r * np.outer(a, a)
        )
        z = z - Derivative(
            y * r, r * g + y * dr * a, h, y * b.enthalpy / f, y * b.cp / f
        )
    return z


def check(x, t, d, e, q, project):
    def z(x, t):
        return slots(x, t, d, e, q, project)

    a = z(x, t)
    v = np.array([0.4, -0.7, 0.3])
    dx = 1e-5
    left, right = z(x - dx * v, t), z(x + dx * v, t)
    assert abs((right.g - left.g) / (2 * dx) - a.v @ v) < 1e-4
    assert abs((right.v - left.v) @ v / (2 * dx) - v @ a.h @ v) < 1e-4
    lo, hi = z(x, t - 0.02), z(x, t + 0.02)
    assert abs((hi.enthalpy - lo.enthalpy) / 0.04 - a.cp) < 1e-6
    assert abs(a.g - t * (hi.g - lo.g) / 0.04 - a.enthalpy) < 1e-4
    clone = slots(
        np.r_[x[0] * 0.4, x[0] * 0.6, x[1:]],
        t,
        np.r_[d[0], d],
        np.r_[e[0], e],
        q,
        project,
    )
    assert abs(clone.g - a.g) < 1e-7
    np.testing.assert_allclose(
        clone.mu(np.r_[x[0] * 0.4, x[0] * 0.6, x[1:]]),
        np.r_[a.mu(x)[0], a.mu(x)],
        atol=1e-6,
    )
    if project:
        edge = slots(np.array([0.3, 0.7, 0.0]), t, d, e, q, project)
        assert (
            max(
                abs(edge.g),
                abs(edge.enthalpy),
                abs(edge.cp),
                *abs(edge.mu(np.array([0.3, 0.7, 0.0]))[:2]),
            )
            < 1e-7
        )
    assert abs(raw(np.array([1.0]), t, e[:1], q).g) < 1e-7


def run():
    base = contrast("study38", parent, 15, 751, X, Y, L, U)
    rows = []
    for b in base:
        ratio = b["gap"] / (R * b["F"])
        rows.append(
            dict(
                vertex=b["vertex"],
                M_added_min=ratio,
                E_span_min_kJmol=4 * R * U * np.arcsinh(np.sqrt(ratio)) / 1000,
            )
        )
    write("bound", rows)
    cases = []
    for q, proj in [(0, False), (0.25, False), (0.5, False), (0.25, True), (0.5, True)]:

        def addition(s, a, x, t):
            return (
                slots(x, t, *field(s, a), q, proj)
                if q
                else Derivative(0, np.zeros(3), np.zeros((3, 3)), 0, 0)
            )

        def model(s, a, x, t):
            return parent(s, a, x, t) + addition(s, a, x, t).mu(x)

        test = contrast("diagnostic", model, 15, 751, X, Y, L, U)
        row = dict(
            capacity=q,
            project=proj,
            Na_contrast_change_Jmol=(test[0]["C"] - base[0]["C"]) * U,
            Na_gap_Jmol=test[0]["gap"] * U,
            best_gap_Jmol=min(r["gap"] for r in test) * U,
        )
        eigen = []
        for i, t in [(15, L), (751, U), (524, DATA[524].t + 10), (741, DATA[741].t)]:
            item = DATA[i]
            s, a, x = item.s, item.a, np.array(item.x)
            d, e = field(s, a)
            if q:
                check(x, t, d, e, q, proj)
            z = addition(s, a, x, t)
            states = ps.states(s, a, model(s, a, x, t), t)
            winner = max(states, key=lambda k: states[k][0])
            row[f"phase{i}"] = winner
            row[f"drive{i}"] = states[winner][0]
            row[f"dCp{i}"] = z.cp
            v = tangent(x)
            row[f"min_curv{i}"] = 1 + np.linalg.eigvalsh(
                v.T @ (parent.state(s, a, x, t).h + z.h) @ v
            )[0] / (R * t)
        for h in np.linspace(0, 1, 81):
            x = X + (Y - X) * h
            v = tangent(x)
            a = addition("NKC", "F", x, U)
            eig = np.linalg.eigvalsh(v.T @ a.h @ v) / (R * U)
            if q and not proj:
                assert (
                    eig[0] > -1e-9
                    and eig[1]
                    <= np.sinh(np.ptp(field("NKC", "F")[1]) / (4 * R * U)) ** 2 + 1e-9
                )
            eigen.extend(eig)
        row.update(min_added=min(eigen), max_added=max(eigen))
        cases.append(row)
    assert all(r["best_gap_Jmol"] > 0 for r in cases)
    write("capacity", cases)
    for a in ["F", "Cl"]:
        d, e = field(ORDER, a)
        write(
            "field_" + a,
            [
                dict(cation=i, d_bohr=j, preference_Jmol=k)
                for i, j, k in zip(ORDER, d, e)
            ],
        )


if __name__ == "__main__":
    run()
