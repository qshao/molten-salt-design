"""Generate small certificates excluding every surviving crystal at a fixed spread."""

import json
from itertools import count
import numpy as np
from scipy.optimize import linprog
from scipy.special import softmax
from base import OUT, N, X, base, trial, solid_u, DATA
from spread import Spread, KL, Inequality
from total import scalar_edge
from problem import Case


class Cover(Spread):
    def __init__(self, cap=19.528, **kw):
        super().__init__(
            ids=(15, 749, 750, 751, 752, 753, 754, 755),
            analytic=False,
            parts=3,
            edges=6,
            **kw,
        )
        self.cap = cap
        # k takes its largest allowed value. t=1/m <= cap / 6.05212.
        self.add(self.t, cap / 6.05212, ("direct",))
        # For k<20, the KF-CsF binary imposes m<0.51. Thus M<10.2
        # and 751 can only survive on NaF under the two-feed bound.
        assert cap < 20
        self.rows.append(self.low(751, "N", 0.0))
        self.pool = []

    def maximize(self, key, lo, hi, end, tol=2e-9, verbose=False, maxiter=60):
        low = [self.extras(key, lo, hi)[end]]
        z = self.k.copy()  # use last coordinate for the common lower-drive slack
        best = None
        for it in range(maxiter):
            rows = self.rows + low
            A = np.stack([r.row for r in rows])
            b = np.array([r.rhs for r in rows]) - A[:, -1] * self.cap
            A[:, -1] = 0
            A[-len(low) :, -1] = 1.0
            res = linprog(
                -z,
                A_ub=A,
                b_ub=b,
                bounds=(None, None),
                method="highs-ds",
                options={
                    "primal_feasibility_tolerance": 1e-9,
                    "dual_feasibility_tolerance": 1e-9,
                },
            )
            if not res.success:
                if best is not None:
                    return best
                raise ArithmeticError((key, lo, hi, res.message))
            W = -res.ineqlin.marginals
            obj = res.x[-1]
            v = res.x.copy()
            v[-1] = self.cap
            dual = [(float(w), r) for w, r in zip(W, rows) if w > 0]
            assert abs(W @ b - obj) < 1e-6 and abs(W[-len(low) :].sum() - 1) < 1e-6
            if best is None or obj < best[0]:
                best = (obj, dual, it)
            if verbose:
                print(it, lo, hi, obj, len(self.rows), self.cap / v[-2])
            if obj < -tol:
                break
            t = self.t @ v
            self.m = 1 / t
            self.M = self.cap / t
            n = len(self.rows)
            self.separate(v, t, self.cap, tol * 0.1)
            if n == len(self.rows):
                break
        return best


def to_table(key, lo, hi, answer):
    obj, dual, it = answer
    return dict(
        key=key,
        lo=lo,
        hi=hi,
        bound=obj,
        iterations=it,
        constraints=[dict(weight=w, label=r.label) for w, r in dual],
    )


def build(cap=19.528, debug=False):
    out = []
    method = Cover(cap)
    for key, u0, u1 in [("N", 0.0, 0.0), ("NK", 0.0, 0.05), ("KC", 0.0, 0.25)]:
        stack = [(u0, u1)]
        while stack:
            lo, hi = stack.pop()
            answers = [
                method.maximize(key, lo, hi, end) for end in range(1 + (lo != hi))
            ]
            answer = max(answers, key=lambda r: r[0])
            if answer[0] < -1e-8:
                out.extend(to_table(key, lo, hi, a) for a in answers)
            elif hi - lo > 1e-5:
                mid = (lo + hi) / 2
                stack.extend([(mid, hi), (lo, mid)])
            else:
                if debug:
                    print("not excluded", key, lo, hi, answer[0], flush=True)
                return None
            if debug:
                print(key, lo, hi, answer[0], answer[2], len(method.rows))
    return dict(cap=cap, proof=out)


if __name__ == "__main__":
    table = build(debug=True)
    if table:
        print("generated", len(table["proof"]))
        (OUT / "cover.json").write_text(json.dumps(table, indent=1))
