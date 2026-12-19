"""Use the curvature inequality on existing drop calorimetry and hot secants."""
import numpy as np
from vapors import R,save,read,OUT
from curvature import kernel
from window_design import levels
from joint_grid import CENTER,SCALE
from matched import BASE,fit,T,H,SD,N
from itertools import combinations

ALL_T=np.r_[T,[1176.,1360.]]
OBS=np.r_[H,CENTER]
UNC=np.r_[SD,SCALE]
COUNT=np.r_[N,[1.,1.]]

def slope_map(idx,scales=UNC):
    # Nonnegative weights on all pairwise H secants of a WLS fit.
    i,j=np.triu_indices(len(idx),k=1)
    left,right=idx[i],idx[j]
    w=1/(scales[left]*scales[right])**2
    dt=ALL_T[right]-ALL_T[left]
    mix=w*dt**2/np.sum(w*dt**2)
    ab,s=kernel(ALL_T[left],ALL_T[right])
    ab0=1/(mix@(1/ab))
    v=(mix/ab)@s*ab0
    coef=np.zeros(len(OBS))
    np.add.at(coef,left,-mix/dt)
    np.add.at(coef,right,mix/dt)
    check=fit(ALL_T[idx],OBS[idx],1/scales[idx]**2)[2] if len(idx)>2 else np.array([-1.,1.])/dt[0]
    assert np.allclose(coef[idx],check)
    assert abs(coef.sum())<1.e-10
    assert abs(coef@ALL_T-1)<1.e-10
    assert abs(coef@(-1/ALL_T)-1/ab0)<1.e-14
    return coef,ab0,v

def triplet(cuts,scales=UNC):
    maps,mean,v=zip(*(slope_map(idx,scales) for idx in cuts))
    assert v[0]>v[1]>v[2]
    a=(v[1]-v[2])/(v[0]-v[2])
    w=np.array([-a,1,a-1])*np.array(mean)/mean[1]
    grad=w@maps
    assert abs(grad@(1/ALL_T))<1.e-12
    return w,np.array(maps),grad

def design():
    # First two windows partition the drop temperatures. Choose by estimated
    # noise magnitude, without inspecting the measured enthalpies.
    for start2 in [0,1]:
        for i in range(1,len(T)-1-start2):
            yield [np.arange(i+1),np.arange(i+start2,len(T)),np.array([9,10])]

def run():
    rows=[]
    for cuts in design():
        w,maps,grad=triplet(cuts)
        vals=maps@OBS-[BASE,BASE,0.]
        D=w@vals
        amp=abs(grad)@UNC
        sd=np.linalg.norm(grad*UNC)
        se=np.linalg.norm(grad*UNC/np.sqrt(COUNT))
        x=np.array([(grad*UNC)[:9].sum(),(grad*UNC)[9:].sum()])
        # In the raw drop study, the reported scatter of the drops within each group
        # may overstate the uncertainty of the mean, but independent averaging may
        # understate calibration offsets. Retain both scenarios for every partition.
        rows.append([T[cuts[0][-1]],T[cuts[1][0]],*w,*vals,D,amp,sd,se,D/sd,D/se,
                     -sum(w[:2]),*x,*grad])
    save('existing.csv','end1 start2 w1 w2 w3 C1 C2 C3 D bound scale scale_means D_over_scale D_over_means baseline_sensitivity coherent_cool coherent_hot '+' '.join('H%d'%i for i in range(11)),rows)
    opt=min(rows,key=lambda r:r[10])
    print('lowest modeled scatter',np.round(opt[:17],4))
    print('over pairs, min/max D and ratio using smaller scales')
    print(np.round([[min(q),max(q)] for q in np.array(rows).T[[8,13]]],4))
    return opt

def predict(opt,grid):
    means=levels(grid,ALL_T)
    values=means@opt[17:]
    names=np.array([r['name'] for r in grid])
    out=[]
    for name in np.unique(names):
        idx=names==name
        v=values[idx]
        center=values[idx&np.array([r['i']==r['j']=='10' for r in grid])].item()
        out.append([name,center,v.min(),v.max(),(opt[8]-center)/opt[10],(opt[8]-center)/opt[11]])
    save('existing_predictions.csv','name center min max scaled_residual scaled_means',out)
if __name__=='__main__':
    opt=run()
    predict(opt,[r for r in read(OUT/'joint_21.csv') if r['state']=='ok'])
