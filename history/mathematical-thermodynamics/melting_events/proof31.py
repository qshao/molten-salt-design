"""Test a fixed inequality from Study 30 on new composition-dependent functions.
Use full derivatives, including changes in contact probabilities."""

import numpy as np
from models31 import ALL, save, V
from audit30 import standards, shifts, WEIGHTS, vector
from gates30 import HI, LO
from separation import solidcases

from witness30 import separate


def run():
    dual = []
    short = []
    rows = []
    cases = []
    for t, h in [
        (659.15, 661.2),
        (659.15, 666.2),
        (651.75, 661.2),
        (651.75, 666.2),
        (651.75, 671.2),
        (645.45, 666.2),
    ]:
        b = 732.5
        s = standards(t, h, b)
        d = shifts(t, h, b)
        ext = np.array([v[3] @ V for v in solidcases(t)])
        assert len(ext) == 35
        assert np.allclose(
            s[:, 0], [v[3] @ V for v in solidcases(t) if v[2] != "absent"]
        )
        mat = []
        for name, m in ALL.items():
            f = vector(m.crust("LNKC").model, t, h, b)
            mat.append(f)
            ok = (-f[-1] - d[:, -1] >= LO) & (-f[-1] - d[:, -1] <= HI)
            limit = f[0] + d[:, 0].max() + ext.max()
            best = ""
            if ok.any():
                u = f[:-1] + d[ok, :-1]
                best = max((u + a[:-1]).min(1).max() for a in s)
            cases.append([t, h, name, ok.sum(), limit, best])
        mat = np.stack(mat)
        ss = s.copy()
        ss[:, -1] += HI
        # Include lower pressure margin and retain the six phase margins.
        aa = np.column_stack([mat, -mat[:, -1]])
        sg = np.column_stack([ss, np.full(33, -LO)])
        dd = np.column_stack([d, -d[:, -1]])
        for iv in ([626, 0, 65, 309, 0, 0, 0, 0], [630, 0, 0, 309, 0, 0, 61, 0]):
            z = np.array(iv) / sum(iv)
            maxima = [(b0 @ z).max() for b0 in (aa, sg, dd)]
            short.append([t, h, *iv, *maxima, sum(maxima)])
        for n in (4, 6, 8):
            abc = [u[:, :n] for u in (aa, sg, dd)]
            weights = separate(*abc)
            upper = sum((u @ weights).max() for u in abc)
            dual.append([t, h, n, upper, *weights, *([0] * (8 - n))])
        for key, w in WEIGHTS.items():
            w = w / w.sum()
            q = mat @ w
            margin = q.max() + (s @ w).max() + (d @ w).max() + w[-1] * HI
            rows.append(
                [
                    t,
                    h,
                    key,
                    len(mat),
                    list(ALL)[q.argmax()],
                    margin,
                    margin / w[0],
                    w[0],
                ]
            )
    save(
        "short",
        "low high V Li K LC hotN hotK upperCs lowerCs liquid solid path margin",
        short,
    )
    save("dual", "low high count upper V Li K LC hotN hotK upperCs lowerCs", dual)
    save("bounds", "low high witness cases limiting margin per_trial w_trial", rows)
    save(
        "individual",
        "low high model pressure_paths trial_all_35 best_with_pressure_33",
        cases,
    )


if __name__ == "__main__":
    run()
