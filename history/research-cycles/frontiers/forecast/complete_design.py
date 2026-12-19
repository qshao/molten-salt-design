"""Classify all minimum-cardinality designs, allowing either side at x=.58."""

from design import OUT, pd, json, test
from opponents import extreme


def run():
    pairs = []
    upper = []
    for row in pd.read_csv(OUT / "design_search24.csv").itertuples():
        train = row.keep.split()
        if row.radius < 10:
            radius, data = test((train, 24))
            assert radius < 10
            upper.append(data)
        else:
            choices = [
                extreme("B10", 24, d, train, 100, z)
                for d in (-1, 1)
                for z in (0.575, 0.583)
            ]
            s = sorted(choices, key=lambda x: x["T"])
            assert s[-1]["T"] - s[0]["T"] > 16.001
            pairs.append(dict(name="B10", L=24, sides=[s[0], s[-1]], train=train))
    (OUT / "design_other.json").write_text(json.dumps(dict(pairs=pairs, upper=upper)))


if __name__ == "__main__":
    run()
