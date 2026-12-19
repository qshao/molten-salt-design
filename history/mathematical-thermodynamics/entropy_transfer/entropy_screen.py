"""Fixed hypotheses. Tabulate pure entropy additions once for all points.
At each composition solve by interpolation in D/T on a temperature grid.
Verify selected calculations with exact thermal iteration in a separate file.
"""

import numpy as np
from base28 import R, save, metrics, SCORE
from shell_entropy import Mechanism, DESCRIPTORS
from binary import inherited, SOLIDS
from bench import cases
import transfer_laws as tr


def proposals():
    for name in DESCRIPTORS:
        for channel in (
            "single",
            "trans",
            "vector",
            "axial",
            "opposed",
            "reverse",
            "series",
            "chain",
        ):
            for n in (0, 4, -1):
                yield Mechanism(name, channel, n)
        for channel in ("trans", "axial"):
            for sampling in ("stub", "site", "space"):
                yield Mechanism(name, channel, 0, sampling)
                yield Mechanism(name, channel, -1, sampling)
        if name in ("rms", "geo", "optical"):
            for channel in ("axial", "trans"):
                yield Mechanism(name, channel, 0, "mole", True)
                yield Mechanism(name, channel, -1, "mole", True)


def bank(j, job, x, h=2.0e-4):
    z = x[:, None] + np.arange(-2, 3) * h
    vals = []
    for m, rule in job:

        def correction(y):
            a = m.value(0, j, y)
            if rule == "absolute":
                a = a - tr.refs(j, y)[1]
            return a

        q = correction(z)
        u = q[:, 2]
        d = (q[:, 0] - 8 * q[:, 1] + 8 * q[:, 3] - q[:, 4]) / (12 * h)
        d2 = (-q[:, 0] + 16 * q[:, 1] - 30 * q[:, 2] + 16 * q[:, 3] - q[:, 4]) / (
            12 * h * h
        )
        v = correction(np.array(0.5))
        p = u + (SOLIDS[:, None] - x) * d
        p[2] -= v
        vals.append([*p, d2, u])
    return np.asarray(vals)


def crossing(temp, base, q):
    # base[solid, T, x] decreasing. Root of max_k(D_k(T)/T + correction_k)
    # Requires monotone contact MOLE slopes only near the highest contact.
    # Enforce descending lookup on the upper envelope per separate phase.
    # Use the *last* nonnegative bracket in case of multiple roots.
    n, m = q.shape[0], q.shape[2]
    out = np.zeros((n, 3, m))
    stride = np.arange(m)
    heat = np.zeros_like(out)
    for k in range(3):
        for i in stride:
            v = base[k, :, i]
            y = -q[:, k, i]
            env = np.maximum.accumulate(v[::-1])
            hi = len(v) - np.searchsorted(env, y, side="left")
            if (hi == len(v)).any():
                raise ValueError("Upper bracket")
            lo = hi - 1
            dt = temp[hi] - temp[lo]
            dh = v[hi] - v[lo]
            ok = hi > 0
            delta = np.divide(dt, dh, out=np.zeros_like(dh), where=ok)
            out[:, k, i] = np.where(ok, temp[lo] + (y - v[lo]) * delta, -np.inf)
            heat[:, k, i] = np.where(ok, -dh / dt * out[:, k, i] ** 2, np.inf)
    active = out.argmax(axis=1)
    T = out.max(axis=1)
    return T, active, np.take_along_axis(heat, active[:, None, :], axis=1)[:, 0]


def panel(j, key, job):
    e = inherited(j, key, "base")
    data = [a for a in cases(j) if a[0] in ("old", "L4", "thesis", "S3", "OR104")]
    x0 = np.concatenate([a[1] for a in data])
    ix = np.cumsum([0] + [len(a[1]) for a in data])
    z = np.arange(1, 200) / 200
    # Thermal nodes resolve the primary contacts to << 0.01 K.
    temp = np.arange(601.0, 1352.0, 1.0)
    b = np.concatenate(
        [e.probe(x0)(t[:, None]) for t in np.array_split(temp, 10)], axis=1
    )
    b = b / temp[None, :, None]
    val = bank(j, job, x0)
    T, s, latent = crossing(temp, b, val[:, :3])
    tt = np.arange(710.0, 1361.0, 10.0)
    cur = np.concatenate(
        [e.probe(z)(t[:, None], True)[3] for t in np.array_split(tt, 6)]
    )
    ratio = (cur / tt[:, None]).min(axis=0)
    q = bank(j, job, z)
    f = (ratio + q[:, 3]) * z * (1 - z) / R
    # Extra repeated sign-change count on the observed composition grid
    r = []
    for i, (m, rule) in enumerate(job):
        good = np.all(np.isfinite(T[i]))
        signs = np.any(b + val[i, :3, None, :] >= 0, axis=0)
        multiple = int(np.sum(np.sum(np.diff(signs, axis=0) != 0, axis=0) > 1))
        prefix = [
            j,
            key,
            rule,
            m.title,
            m.name,
            m.channel,
            m.n,
            m.sampling,
            int(m.invert),
            f[i].min(),
            z[f[i].argmin()],
            latent[i].min(),
            multiple,
            int(good),
        ]
        for (name, x, t, w), a, k in zip(data, ix[:-1], ix[1:], strict=True):
            if not good:
                r.append(prefix + [name, *[np.nan] * 10])
                continue
            err = T[i, a:k] - t
            p = np.argmax(abs(err))
            r.append(
                prefix
                + [
                    name,
                    *metrics(err),
                    x[p],
                    err[p],
                    np.sum(abs(err) > 15),
                    np.sum(s[i, a:k] == 2),
                    np.max(abs(err / w)),
                ]
            )
    return r


def main():
    rows = []
    job = [(m, "add") for m in proposals()]
    for j in (3, 4):
        for key in ("coherent", "trace"):
            rows.extend(
                panel(
                    j,
                    key,
                    job + ([(m, "absolute") for m in proposals()] if j == 3 else []),
                )
            )
    save(
        "entropy_grid",
        "j law rule name source channel n sampling inv kmin kx Lmin multiple bracketed sample "
        + SCORE
        + " xworst signed over15 compound peak_width",
        rows,
    )


if __name__ == "__main__":
    main()
