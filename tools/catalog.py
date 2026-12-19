"""Catalog every CSV and retain model labels with original table and record numbers."""

from pathlib import Path
import csv
import gzip
import hashlib
import collections

base = Path(__file__).resolve().parents[1]
hist = base / "history"
docs = base / "docs"
keys = set(
    "model models model_id law method variant candidate family ansatz rule closure formulation mechanism form equation liquid predictor hypothesis strategy correction scheme".split()
)
cols = "panel model n systems rms_K equal_system_rms_K peak_K peak_id worst_three above40 below10 all_pass widths inside max_outside_K".split()
tables = []
scores = []
entries = []
with (docs / "history.sha256").open("w") as m:
    for path in sorted(hist.rglob("*")):
        if not path.is_file() or set(path.parts) & {
            "__pycache__",
            ".ruff_cache",
            ".pytest_cache",
        }:
            continue
        ref = str(path.relative_to(base))
        print(hashlib.sha256(path.read_bytes()).hexdigest(), ref, sep="  ", file=m)
        if not ref.endswith((".csv", ".csv.gz")):
            continue
        with (gzip.open if ref.endswith(".gz") else open)(
            path, "rt", encoding="utf-8-sig", newline=""
        ) as f:
            reader = csv.reader(f)
            header = next(reader, [])
            fields = [(i, key) for i, key in enumerate(header) if key.lower() in keys]
            eligible = set(cols) <= set(header)
            n = 0
            labels = collections.defaultdict(list)
            for n, row in enumerate(reader, 1):
                for i, key in fields:
                    if i < len(row) and row[i].strip():
                        labels[(key, row[i])].append(n)
                if eligible:
                    data = dict(zip(header, row))
                    if data.get("n") == "391" and data.get("systems") == "34":
                        scores.append([ref, n] + [data[k] for k in cols])
            tables.append([ref, n, len(header), " | ".join(header)])
            for (k, label), idx in sorted(labels.items()):
                entries.append([ref, k, label, len(idx), idx[0], idx[-1]])
for name, header, items in [
    ("tables", "path records columns fields".split(), tables),
    ("models", "path field label records first_record last_record".split(), entries),
    ("model_scores", ["path", "record"] + cols, scores),
]:
    with (docs / (name + ".csv")).open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(items)
    print(name, len(items))
