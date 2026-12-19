"""Create an offline reproducibility package without checkpoints or publisher PDFs."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import hashlib

root=Path(__file__).resolve().parent.parent
study=root/'consistency'
base=['thermal_pairs.py','flinak_bounds.py','flinak_heat.py','thermal_pairs.pdf',
      'thermal_pairs.tex','thermal_comparison.pdf']
files=[root/f for f in base]
for folder in [root/'ordering',study]:
    files.extend(f for f in folder.iterdir() if f.suffix in {'.py','.csv','.md','.tex','.sh','.pdf','.png'})
files.extend(f for f in study.glob('inputs/*.csv'))
files.extend(f for f in study.glob('results/*.csv') if not f.name.startswith('check_'))
archive=root/'consistency_study.zip'
with ZipFile(archive,'w',compression=ZIP_DEFLATED,compresslevel=8) as z:
    z.writestr('README.md','# Molten LiF–KF and FLiNaK\n\nStart with [the report](consistency/report.pdf) and [the reproduction guide](consistency/README.md).\n')
    manifest=[]
    for f in sorted(files):
        content=f.read_bytes()
        name=f.relative_to(root).as_posix()
        manifest.append(hashlib.sha256(content).hexdigest()+'  '+name)
        z.writestr(name,content)
    z.writestr('SHA256SUMS','\n'.join(manifest)+'\n')
with ZipFile(archive) as z:
    assert z.testzip() is None
    print(archive.name,len(z.namelist()),'files,',archive.stat().st_size,'bytes')
