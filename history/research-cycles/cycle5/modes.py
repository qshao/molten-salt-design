"""Electronic response proxies and partitions for competing sites."""

from bounds import HERE
from lab import (
    Law,
    R,
    np,
    CORE,
    Derivative,
    indices,
    features,
    ps,
    run,
    save,
    ORDER,
    combinations,
    lru_cache,
)
from rubidium36 import polar, EH
from dataclasses import dataclass


def energy(f):
    z = 2 / np.sqrt(3) * np.sinh(np.arcsinh(1.5 * np.sqrt(3) * f) / 3)
    assert abs(z + z**3 - f) < 1e-10
    return 0.5 * z * z + 0.25 * z**4 - z * f


@lru_cache(None)
def modes(s, a):
    d, k, b, A, p, T, H = polar(s, a)
    thermal = R * features(s, a)["Tm"]
    f, g = np.sqrt(2 * np.array([p[0, 1], p[1, 2]]) / thermal)
    q, r = -d[1] * np.diff(1 / d)
    u = 6 * thermal * (energy(f + g) - energy(f) - energy(g))
    v = 6 * thermal * (energy(f - g) - energy(f) - energy(g))
    return dict(
        linear=-6 * thermal * f * g,
        aligned=u,
        opposed=v,
        average=(u + v) / 2,
        neutral=-6 * EH * q * r / d[1],
        q_sum=q + r,
        q_diff=q - r,
        f=f,
        g=g,
    )


def electronic(name, s, a, t):
    if name == "choice":
        e = features(s, a)["net"] / 6
        m = np.exp(-e / (R * t))
        z = m / (1 + m)
        return (
            -6 * R * t * np.log((1 + m) / 2),
            6 * z * e,
            6 * e * e * z * (1 - z) / (R * t * t),
            0,
        )
    e = modes(s, a)[name]
    return e, e, 0, 0


@dataclass(frozen=True)
class Shell:
    name: str
    base: object = CORE

    def state(self, s, a, x, t):
        if s != "".join(sorted(s, key=ORDER.index)):
            v = np.argsort([ORDER.index(i) for i in s])
            w = np.argsort(v)
            z = self.state("".join(s[i] for i in v), a, x[v], t)
            return Derivative(z.g, z.v[w], z.h[np.ix_(w, w)], z.enthalpy, z.cp)
        out = self.base.state(s, a, x, t)
        if len(s) < 3:
            return out
        G = H = C = 0.0
        v = np.zeros(len(s))
        h = np.zeros((len(s), len(s)))
        for ix, tri in indices(s):
            ix = ix[np.argsort([ORDER.index(k) for k in tri])]
            tri = "".join(s[i] for i in ix)
            E = -features(tri, a)["p"] if self.name.endswith("P") else -2900.0
            n = np.array([1, 1, 1])
            if self.name.startswith("large"):
                n[2] = 4
            if self.name.startswith("tiny"):
                n[0] = 4
            y = x[ix]
            prob = (6 if n.sum() == 3 else 30) * np.prod(y**n)
            l = n / y
            dp = prob * l
            ddp = prob * (np.outer(l, l) - np.diag(l / y))
            b = np.expm1(-E / (R * t))
            Z = 1 + prob * b
            density = prob * (1 + b) / Z
            G -= R * t * np.log(Z)
            H += density * E
            C += density * (1 - density) * E**2 / (R * t * t)
            v[ix] -= R * t * b / Z * dp
            h[np.ix_(ix, ix)] -= R * t * b / Z * (ddp - b / Z * np.outer(dp, dp))
        return out + Derivative(G, v, h, H, C)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


def five():
    return {
        **ps.controls(),
        "core": Law("none"),
        **{
            n: Law(n, electronic)
            for n in ["linear", "aligned", "opposed", "average", "neutral", "choice"]
        },
        **{
            n: Shell(n)
            for n in ["threeP", "tinyP", "largeP", "threeLu", "tinyLu", "largeLu"]
        },
    }


if __name__ == "__main__":
    import sys
    from folds import cv, errors

    out = HERE / "results"
    models = five()
    if "tests" not in sys.argv:
        for k in ["threeP", "largeP"]:
            del models[k]
    run(models, out)
    if len(sys.argv) == 1:
        save(
            out / "modes.csv",
            [
                dict(s=s, a=a, **features(s, a), **modes(s, a))
                for a in ["F", "Cl"]
                for s in map("".join, combinations(ORDER, 3))
            ],
        )
        cv(errors(out), out)
