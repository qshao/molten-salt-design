"""Thermodynamic and sampling checks on the conserved population models."""

from itertools import combinations
import numpy as np
from context42 import OUT, save, ORDER, tangent, R, Model
from conserved42 import catalog42, solution
from validate import check


def run():
    rng = np.random.default_rng(425180)
    models = catalog42()
    curv = []
    checks = []
    count = 0
    for a in ("F", "Cl"):
        for size in range(2, 6):
            for c in combinations(ORDER, size):
                s = "".join(c)
                x = rng.dirichlet(np.full(size, 2.5))
                for name, m in models.items():
                    if size > 2:
                        d = check(
                            len(checks),
                            s,
                            a,
                            x,
                            rng.uniform(490.0, 1480.0),
                            name,
                            m,
                            rng,
                        )
                        checks.append(d)
                for j in range(25):
                    t = float(rng.choice([450, 600, 850, 1150, 1500]))
                    x = rng.dirichlet(np.full(size, 0.7 if j > 4 else 1.0))
                    face_mu = face_g = 0
                    if j < size:
                        x[j] = 1e-10
                        x /= x.sum()
                    z = tangent(x)
                    ref = Model().state(s, a, x, t)
                    for name, m in models.items():
                        st = m.state(s, a, x, t)
                        e = 1 + np.linalg.eigvalsh(z.T @ st.h @ z) / (R * t)
                        if name == "P12_free_rep" or size == 2:
                            assert (
                                abs(st.g - ref.g) < 1e-7
                                and np.max(np.abs(st.mu(x) - ref.mu(x))) < 1.0e-6
                            )
                        if j < size:
                            mask = np.arange(size) != j
                            xx = x[mask] / x[mask].sum()
                            q = m.state(s[:j] + s[j + 1 :], a, xx, t)
                            face_mu = np.max(np.abs(st.mu(x)[mask] - q.mu(xx)))
                            face_g = abs(st.g - q.g)
                            assert face_mu < 0.01 and face_g < 0.001
                        if size == 2:
                            err = 0
                        else:
                            info = solution(s, a, tuple(x), m.kind, m.balanced)
                            err = info[-1]
                            if m.balanced:
                                assert err < 3.0e-12
                        assert (
                            abs(st.enthalpy - ref.enthalpy) < 1.0e-8
                            and abs(st.cp - ref.cp) < 1e-9
                        )
                        curv.append(
                            dict(
                                model=name,
                                system=s + "-" + a,
                                T=t,
                                xx="/".join(map(str, x)),
                                lo=e.min(),
                                hi=e.max(),
                                err=err,
                                face_mu=face_mu,
                                face_g=face_g,
                            )
                        )
                    count += 1
    save(OUT / "balance_checks.csv", checks)
    save(OUT / "balance_curvature.csv", curv)
    for k in models:
        print(k, len(checks), count, min(r["lo"] for r in curv if r["model"] == k))


if __name__ == "__main__":
    run()
