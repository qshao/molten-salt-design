from core import (
    IDS,
    BIG,
    DATA,
    REF,
    read,
    OUT,
    save,
    PARENTS,
    predict,
    triads,
    stats,
    law,
    TAGS,
    tie,
    locate,
    key,
)
from route import grammar
import numpy as np


def study():
    valid = {
        (r["parent"], r["name"]): float(r["low"]) > 0 for r in read(OUT / "guard.csv")
    }
    parents = {
        (r["law"], int(r["id"])): float(r["error"]) for r in REF if r["law"] in PARENTS
    }
    basis = {
        (r["parent"], r["op"], int(r["id"])): float(r["error"])
        for r in read(OUT / "basis_points.csv")
    }
    quads = {}
    rows = []
    errors = {}
    for name, ops in grammar():
        for parent in PARENTS:
            err = {}
            for i in IDS:
                q = DATA[i]
                if len(q.s) == 2:
                    err[i] = parents[parent, i]
                if len(q.s) == 3:
                    err[i] = basis[parent, ops[q.s, q.a], i]
                if len(q.s) == 4:
                    k = (parent, i, tuple(ops[z, q.a] for _, z in triads(q.s, q.a)))
                    if k not in quads:
                        quads[k] = predict(i, parent, ops)[0] - q.t
                    err[i] = quads[k]
            m = stats(IDS, err)
            m.update({k + "89": v for k, v in stats(BIG, err).items()})
            model = law(parent, ops)
            status, v = tie(TAGS[5], model)
            if status != "ok":
                v = (np.full(3, np.nan), np.nan)
            ref, t, _ = locate(TAGS[5][-1])
            rows.append(
                dict(
                    parent=parent,
                    name=name,
                    positive=int(valid[parent, name]),
                    **m,
                    low=err[768],
                    high=err[19],
                    rb=err[524],
                    Cl=err[17],
                    cs=err[751],
                    nkc_status=status,
                    nkc_Terr=v[1] - t,
                    nkc_dx=max(abs(ref - v[0])),
                )
            )
            if valid[parent, name]:
                errors[parent, name] = err
    save("screen", rows)
    return errors


def cv(errors):
    # Rescore each distinct group after complete re-selection on the remainder.
    groups = {
        "chemistry": lambda i: [key(i)],
        "halide": lambda i: [DATA[i].a],
        "cation": lambda i: list(DATA[i].s),
        "order": lambda i: [str(len(DATA[i].s))],
    }
    rows = []
    ledger = []
    for family, group in groups.items():
        for hold in sorted({g for i in BIG for g in group(i)}):
            test = [i for i in BIG if hold in group(i)]
            train = [i for i in BIG if hold not in group(i)]
            scores = {k: stats(train, v) for k, v in errors.items()}
            for label in ("balanced", "minimax", "rms"):

                def rank(k):
                    r = scores[k]
                    if label == "minimax":
                        return r["peak"], r["balanced"], -r["passes"], k
                    return r[label], r["peak"], -r["passes"], k

                champ = min(scores, key=rank)
                possible = [k for k in scores if rank(k)[:-1] == rank(champ)[:-1]]
                alt = [stats(test, errors[k]) for k in possible]
                rows.append(
                    dict(
                        family=family,
                        hold=hold,
                        criterion=label,
                        parent=champ[0],
                        formula=champ[1],
                        ties=len(possible),
                        best_tied_peak=min(q["peak"] for q in alt),
                        worst_tied_peak=max(q["peak"] for q in alt),
                        **stats(test, errors[champ]),
                    )
                )
                for i in test:
                    ledger.append(
                        dict(
                            family=family,
                            hold=hold,
                            criterion=label,
                            id=i,
                            key=key(i),
                            error=errors[champ][i],
                        )
                    )
    save("folds", rows)
    save("fold_points", ledger)
    summary = []
    for family in groups:
        for label in ("balanced", "minimax", "rms"):
            v = [r for r in ledger if r["family"] == family and r["criterion"] == label]
            e = np.array([r["error"] for r in v])
            summary.append(
                dict(
                    family=family,
                    criterion=label,
                    n=len(e),
                    rms=np.sqrt(np.mean(e**2)),
                    peak=max(abs(e)),
                    passes=sum(abs(e) < 10),
                    ties=sum(
                        q["ties"] > 1
                        for q in rows
                        if q["family"] == family and q["criterion"] == label
                    ),
                )
            )
    save("holdouts", summary)


if __name__ == "__main__":
    cv(study())
