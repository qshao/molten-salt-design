"""Parameter-free inequalities for slopes of independent binary modes.

u=1/T, v=u**2. For disjoint temperature intervals [a,b], mean
T^2 CpE under uniform u equals a*b times the conventional CpE secant.
"""
from itertools import combinations
import numpy as np
from vapors import R,read,OUT,save
from window_design import levels,BASE,LABELS,GROUPS
from matched import T,H,SD,N
from joint_grid import CENTER,SCALE

def kernel(left,right):
    x=1/np.asarray(left)
    y=1/np.asarray(right)
    return 1/(x*y),(x*x+x*y+y*y)/3

def contrast(left,right,background_free=False):
    ab,v=kernel(left,right)
    if background_free:
        v=1/ab
        ab=np.ones(3)
    a=(v[1]-v[2])/(v[0]-v[2])
    return np.array([-a,1,a-1])*ab/ab[1]

def scan(rows,write=True):
    # Disjoint 50 K intervals, ordered by temperature.
    ts=np.arange(800.,1301.,50.)
    mean=np.diff(levels(rows,ts),axis=1)/50
    name=np.array([r['name'] for r in rows])
    group=np.isin(name,GROUPS['two_IR'])
    candidates=[]
    tests=[]
    for idx in combinations(range(len(ts)-1),3):
        axes=list(idx)
        edges=ts[axes]
        for bg in [False,True]:
            w=contrast(edges,edges+50,bg)
            D=mean[:,axes]@w
            assert np.max(abs(D[name=='inverse']))<1.e-8
            lo=min(D[group])
            high=max(D[group])
            candidates.append([int(bg),*edges,*w,lo,high,lo/abs(w).sum(),np.linalg.norm(w),
                               w.sum(),w@(edges+25.-1000)])
            if idx==(0,4,9):
                for tag in LABELS:
                    sel=name==tag
                    central=sel&np.array([r['i']==r['j'] and float(r['z1176'])==0. for r in rows])
                    worst=np.flatnonzero(sel)[D[sel].argmin()]
                    tests.append([tag,int(bg),sum(sel),D[central].item(),min(D[sel]),max(D[sel]),
                                  rows[worst]['z1176'],rows[worst]['z1360']])
    for bg in [0,1]:
        best=max((r for r in candidates if r[0]==bg),key=lambda r:r[9])
        fixed=next(r for r in candidates if r[:4]==[bg,800,1000,1250])
        print('best and fixed',*[np.round(r,4) for r in [best,fixed]])
    if write:
        save('contrasts.csv','cancel_background first middle last w1 w2 w3 IR_min IR_max tolerance norm baseline_error linear_error',candidates)
        save('curvature.csv','name cancel_background n center minimum maximum worst_z1176 worst_z1360',tests)
    return tests

def modes(t,d,bias=0.):
    """Excess H for one two-state mode with gap 2*R*d.

    bias = half the log of ground to excited state multiplicity.
    """
    return -R*d*np.tanh(d/np.asarray(t)+bias)

def checks():
    out=[]
    ts=np.arange(800.,1301.,50.)
    # D divided by D scale. Use the analytic integral of each binary mode.
    for bias in [0.,.5,1.,-1.,-2.,-3.,-4.,-5.]:
        gap=np.geomspace(10.,15000.,1501)
        c=np.diff(modes(ts,gap[:,None],bias),axis=1)/50.
        largest=[]
        for idx in combinations(range(len(ts)-1),3):
            left=ts[list(idx)]
            w=contrast(left,left+50)
            q=c[:,idx]@w
            largest.append(q.max())
            if bias>=0:assert q.max()<1.e-8
        q=c[:,[0,4,9]]@contrast(ts[[0,4,9]],ts[[0,4,9]]+50)
        j=q.argmax()
        out.append([bias,np.exp(-2*bias),gap[j],q[j],max(largest),*c[j,[0,4,9]]])
    save('counterexample.csv','bias multiplicity_ratio d_K Dfixed Dany C1 C2 C3',out)
    return out

if __name__=='__main__':
    scan([r for r in read(OUT/'joint_21.csv') if r['state']=='ok'])
    print(np.round(checks(),3))
