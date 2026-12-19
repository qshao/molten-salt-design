"""Search for unobserved spectral fits between the calibration grid points.

Bisect rectangles in (h,J). Positive stable z increases with each parameter.
H_o and minimized G_o both decrease. Enclose each separately, including the
common thermal reference G(Tb). Candidate cells need only pass necessary tests.
Double precision interval screening with padding, not a formal proof.
"""
import numpy as np
from scipy.special import xlogy
from vapors import save,read,R,OUT
from joint_grid import TB,PEAKS,LI,KF,modes,CENTER,SCALE
from curvature import contrast
from coordination import SREF

T=np.array([TB,1176.,1360.,800.,1000.,1250.,850.,1050.,1300.])
A=T[3:6]
W=contrast(A,A+50,True)
COEF=np.r_[-W,W]/50
TOL=1.e-6

def endpoints(h,j,idx):
    a=h[:,None]; b=j[:,None]
    t=T[idx]
    lo=np.zeros((len(h),len(t)))
    hi=np.ones_like(lo)
    for _ in range(46):
        z=(lo+hi)*.5
        test=z<np.tanh((a+b*z)/t)
        lo=np.where(test,z,lo)
        hi=np.where(test,hi,z)
    H=-R*z*(a+.5*b*z)
    if idx.start==0:
        v=z[:,0]
        H[:,0]+=.5*R*TB*(xlogy(1+v,1+v)+xlogy(1-v,1-v))
    return H

def pack(cells,idx):
    left=endpoints(*cells[:,:2].T,idx)
    right=endpoints(*cells[:,2:].T,idx)
    assert np.all(left>=right-1.e-8)
    return right-TOL,left+TOL

def run(tag,levels=15):
    w=[*PEAKS[tag],LI[0],KF[0]]
    vib=np.array([modes(w,t,2)[int(i!=0)] for i,t in enumerate(T)])
    shift=vib[1:3]-vib[0]-SREF*TB
    center=CENTER-CENTER[0]
    known=[r for r in read(OUT/'joint_21.csv') if r['name']==tag+'_1_2']
    knots=np.array([[float(r[k]) for k in ['h','J','dh','hot']] for r in known])
    k=endpoints(*knots[:,:2].T,slice(0,3))
    assert np.max(abs(k[:,1:3]-k[:,0,None]+shift-knots[:,2,None]-knots[:,3,None]*[0.,184.]))<TOL
    cells=np.array([[.001,0.,6000.,2500.]])
    out=[]
    for depth in range(levels+1):
        lo,hi=pack(cells,slice(0,3))
        a=lo[:,1:3]-hi[:,0,None]+shift
        b=hi[:,1:3]-lo[:,0,None]+shift
        keep=np.all((b>=center-SCALE)&(a<=center+SCALE),axis=1)
        cells=cells[keep]
        if depth>=6:
            y,z=pack(cells,slice(3,None))
            y+=vib[3:];z+=vib[3:]
            lower=np.minimum(y*COEF,z*COEF).sum(axis=1)
            upper=np.maximum(y*COEF,z*COEF).sum(axis=1)
            # Discard cells with enough separation, subdivide only unresolved ones.
            goal=2.23 if tag=='V46' else 2.56
            n=len(cells)
            refine=lower<=goal
            cells=cells[refine]
            out.append([tag,depth,n,len(cells),lower.min(),upper.max(),goal])
            print(out[-1],flush=True)
            if not len(cells):return out
        if depth==levels:break
        mid=(cells[:,:2]+cells[:,2:])/2
        a=np.c_[cells[:,:2],mid]
        b=np.c_[mid,cells[:,2:]]
        c=np.c_[cells[:,0],mid[:,1],mid[:,0],cells[:,3]]
        d=np.c_[mid[:,0],cells[:,1],cells[:,2],mid[:,1]]
        cells=np.r_[a,b,c,d]
        if len(cells)>500000:break
    return out
if __name__=='__main__':
    result=run('V46',22)+run('V51',22)
    for key in PEAKS:assert [r for r in result if r[0]==key][-1][3]==0
    save('box_check.csv','name depth retained unresolved D_lower D_upper target',result)
