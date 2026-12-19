"""Run the two halves of the audit on two CPUs, with resumable checkpoints."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import csv
import sys
from joint_grid import LABELS,OUT,run,read,HEADER

def chunk(part):
    labels=LABELS[:6] if part==0 else LABELS[6:]
    path=OUT/f'grid_{part}.partial'
    run(21,path,labels)
    return path

def combine():
    rows=sum((read(OUT/f'grid_{i}.partial') for i in range(2)),[])
    assert len(rows)==21**2*len(LABELS)
    assert {(r['name'],int(r['i']),int(r['j'])) for r in rows}=={(n,i,j) for n in LABELS for i in range(21) for j in range(21)}
    with open(OUT/'joint_21.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=HEADER)
        w.writeheader()
        w.writerows(sorted(rows,key=lambda r:(int(r['i']),int(r['j']),LABELS.index(r['name']))))

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        print(list(pool.map(chunk,[0,1])))
    combine()
