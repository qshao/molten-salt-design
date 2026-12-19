"""Independently check angular geometry and novel solid-energy bounds."""

from context40 import OUT, read, MODEL, sp, np
from angles import coordinates, item
from missing_solid import get


def geometry():
    rows = read(OUT / "plot_paths.csv")
    test_count = 0
    for row in rows:
        if row["px"] != "0.0" or row["ratio_dx"] != "0.0":
            continue
        i, k = int(row["target"]), int(row["liquid_feed"])
        j = "NKC".index(row["host"])
        x = item(i)[0]
        y = item(k)[0]
        z, t = map(lambda a: float(a.mid), coordinates(x, j))
        f, h = map(lambda a: float(a.mid), coordinates(y, j))
        cap = float(row["solute_cap"])
        b = float(row["composition_bound"])
        for v in np.linspace(0, 1, 51):
            u = np.tanh(z + v * (f - z))
            theta = t + v * (h - t)
            X = np.array(
                [
                    u * u,
                    (1 - u * u) * np.sin(theta) ** 2,
                    (1 - u * u) * np.cos(theta) ** 2,
                ]
            )
            d = (1 - u * u) * (
                2
                * u
                * (f - z)
                * np.array([1.0, -(np.sin(theta) ** 2), -(np.cos(theta) ** 2)])
                + (h - t) * np.sin(2 * theta) * np.array([0, 1, -1])
            )
            assert abs(sum(d)) < 1e-10
            for p in np.linspace(0, cap, 21):
                a = np.array([1 - p, 0, p]) - X
                c = (a / X) @ d / np.sqrt(((a / X) @ a) * ((d / X) @ d))
                assert c + 1e-12 >= (b - 1) / (b + 1)
                test_count += 1
    print("Angle comparisons", test_count)


def solids():
    for r in read(OUT / "missing_vertices.csv"):
        m = MODEL if r["model"] == "Study38" else sp
        t = float(r["T_K"])
        y = np.fromstring(r["vertex"], sep="/")
        assert min(y) > -1e-9 and abs(sum(y) - 1) < 1e-8
        q = get(m, int(r["target"]), t)
        f = [(get(m, int(i), t) - q) @ y for i in r["lower_feeds"].split("/")]
        assert -1e-4 <= max(f) < 1e-4
    print("Solid vertices", len(read(OUT / "missing_vertices.csv")))


if __name__ == "__main__":
    geometry()
    solids()
