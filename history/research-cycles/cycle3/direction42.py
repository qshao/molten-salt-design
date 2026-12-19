"""One additional site modifies the allowed ternary contacts."""

from dataclasses import dataclass
import numpy as np
from trimer42 import TREF
from chloride_phase42 import MODELS
from context42 import Model, R, OUT, save
from surfaces import Derivative
from transfer42 import evaluate
from fractions42 import task
import multiprocessing as mp


@dataclass(frozen=True)
class Directed:
    sign: int
    thermal: bool

    def state(self, s, a, x, t):
        assert a == "Cl" and set(s) <= set("LNK")
        ref = Model(keep=("radial", "block")).state(s, a, x, t)
        if s != "LNK":
            return ref
        x = np.array(x)
        d = self.sign * np.array([1.0, 0.0, -1.0])
        f = 1 + d @ x
        scale = -8700 * (t / TREF if self.thermal else 1.0)
        p = x.prod()
        dp = p / x
        ddp = p * (1 - np.eye(3)) / np.outer(x, x)
        st = Derivative(
            f * p,
            f * dp + p * d,
            f * ddp + np.outer(d, dp) + np.outer(dp, d),
            0.0 if self.thermal else f * p,
            0.0,
        )
        return ref + st * scale

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


DIRECTION = {
    k + u: Directed(sign, re)
    for k, sign in [("small", 1), ("large", -1)]
    for u, re in [("H", False), ("S", True)]
}
MODELS.update(DIRECTION)


def main():
    with mp.Pool(4) as p:
        out = p.map(evaluate, list(DIRECTION))
        fr = p.map(
            task, [(n, 100000) for n in ["smallH", "smallS", "linearS", "closedH"]]
        )
    for j, k in enumerate(["events", "history", "reactions", "scores"]):
        save(OUT / ("directed_" + k + ".csv"), [q for r in out for q in r[j]])
    save(OUT / "directed_fractions.csv", [q for r in fr for q in r])
    for r in out:
        print(
            r[0][0]["model"],
            [
                (
                    q["W"],
                    float(round(q["peak"], 2)),
                    float(round(q["rms"], 2)),
                    int(q["pass10"]),
                )
                for q in r[3]
                if q["panel"] in ["LuT", "all"]
            ],
        )


if __name__ == "__main__":
    main()
