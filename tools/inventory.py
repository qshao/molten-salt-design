from pathlib import Path
import os
import ast
import collections
import csv
import sys
import hashlib

base = Path(__file__).resolve().parents[1]

os.chdir(base / "history")
roots = ["mathematical-thermodynamics", "research-cycles", "research-plan"]
rows = []


def analyze(path):
    s = path.read_text()
    a = ast.parse(s)
    code = ast.dump(a)

    def h(t):
        return hashlib.sha256(t.encode()).hexdigest()

    fs = [f for f in ast.walk(a) if isinstance(f, ast.FunctionDef)]
    imports = {
        x.name.split(".")[0]
        for f in ast.walk(a)
        if isinstance(f, ast.Import)
        for x in f.names
    } | {
        (f.module or "").split(".")[0]
        for f in ast.walk(a)
        if isinstance(f, ast.ImportFrom)
    }
    return dict(
        path=str(path),
        lines=len(s.splitlines()),
        functions=len(fs),
        checks=sum(isinstance(f, ast.Assert) for f in ast.walk(a)),
        path_mutation=int("sys.path." in s),
        dynamic=int(
            any(q in s for q in ["__globals__", "exec(", "eval(", "importlib."])
        ),
        subprocess=int("subprocess" in s),
        abs_home=int("/home/" in s),
        main=int("__main__" in s),
        imports=" ".join(sorted(imports)),
        sha256=h(s),
        ast_sha256=h(code),
    )


for root in roots:
    for p in sorted(Path(root).rglob("*.py")):
        if not any(k.startswith(".") for k in p.parts):
            rows.append(analyze(p))
with open(base / "docs/audit/inventory.csv", "w") as f:
    w = csv.DictWriter(f, fieldnames=rows[0])
    w.writeheader()
    w.writerows(rows)
names = {Path(r["path"]).stem for r in rows}
print(
    "Files",
    len(rows),
    "unique",
    len({r["ast_sha256"] for r in rows}),
    "duplicate stems",
    sum(
        j > 1 for j in collections.Counter(Path(r["path"]).stem for r in rows).values()
    ),
)
for k in list(rows[0])[1:9]:
    print(k, sum(r[k] for r in rows))
print(
    "third party candidates",
    sorted(
        {x for r in rows for x in r["imports"].split()}
        - sys.stdlib_module_names
        - names
    ),
)
files = [
    p
    for root in roots
    for p in Path(root).rglob("*")
    if p.is_file() and not any(k.startswith(".") for k in p.parts)
]
print(collections.Counter(p.suffix for p in files).most_common(35))
print(
    "Largest",
    [
        (str(p), p.stat().st_size)
        for p in sorted(
            [p for p in files if p.suffix != ".zip"], key=lambda p: -p.stat().st_size
        )[:4]
    ],
)
