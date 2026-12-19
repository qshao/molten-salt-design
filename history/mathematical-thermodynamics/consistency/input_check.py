"""Optional provenance check against local copies of the nine NIST text tables."""
import csv
import hashlib
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent

def rows(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))
def check(folder):
    bundle=rows(HERE/'inputs/janaf.csv')
    count=0
    for source in rows(HERE/'inputs/janaf_sources.csv'):
        table=source['table']
        text=(folder/(table+'.txt')).read_bytes()
        assert hashlib.sha256(text).hexdigest()==source['sha256']
        data=[s.split('\t') for s in text.decode('latin1').splitlines()[2:] if s.strip()]
        h0=next(float(r[5]) for r in data if r[0]=='298.15')
        included=[r for r in bundle if r['table']==table]
        values=[r for r in data if 700<=float(r[0])<=1400]
        assert len(values)==len(included)
        for row,observed in zip(values,included):
            t,cp,s,h,hf=[float(z) for z in list(observed.values())[1:]]
            assert [t,cp,s]==[float(z) for z in row[:3]]
            assert abs(float(row[4])*1000-h)<1.e-6
            assert abs(hf-h0*1000)<1.e-6
            count+=1
    print('All checksums agree with the manifest.',count,'verified records.')
    assert count==len(bundle)==78
if __name__=='__main__':
    check(Path(sys.argv[1]))
