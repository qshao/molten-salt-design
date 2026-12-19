"""Four-enthalpy experiment. Optimize endpoint precision on an explicit grid."""
from itertools import combinations
import numpy as np
from vapors import OUT,save,read
from curvature import contrast
from window_design import levels,GROUPS,LABELS
from matched import SD,N

def select(rows,write=True):
    t=np.arange(800.,1301.,25.)
    full=levels(rows,t)
    names=np.array([r['name'] for r in rows])
    mix=np.isin(names,GROUPS['two_IR'])
    mat=full[mix]
    all_results=[]
    choices=[]
    for bg in [False,True]:
        weights=[]
        for idx in combinations(range(len(t)),4):
            x=t[list(idx)]
            if min(np.diff(x))<50:continue
            c=contrast(x[:-1],x[1:],bg)
            w=np.zeros(len(t))
            w[list(idx)]=np.convolve(c/np.diff(x),[-1,1])
            assert abs(w.sum())<1.e-12 and abs(w@(1/t))<1.e-12
            if bg:assert abs(w@t)<1.e-12
            weights.append(w)
        W=np.vstack(weights)
        D=W@mat.T
        lo=D.min(axis=1)
        hi=D.max(axis=1)
        norm=np.linalg.norm(W,axis=1)
        l1=np.sum(abs(W),axis=1)
        # Zero threshold vs two separated intervals. Equal absolute errors
        # per enthalpy reading. Select only on the specified spectral family.
        targets={'independent':lo/norm,'bounded':lo/l1}
        for opt,values in targets.items():
            for span in [1100,1200,1300]:
                ok=np.max(abs(W[:,t>span]),axis=1,initial=0)==0
                j=np.argmax(np.where(ok,values,-np.inf))
                w=W[j]
                idx=w!=0
                x=t[idx]
                assert len(x)==4
                sens=w@(0.5*(t-1000)**2)
                contrastval=full@w
                assert np.max(abs(contrastval[names=='inverse']))<1.e-7
                row=[int(bg),opt,span,*x,*w[idx],lo[j],hi[j],norm[j],lo[j]/norm[j],lo[j]/l1[j],
                     w@t,sens,lo[j]/norm[j]/1.96,lo[j]/l1[j]/2]
                choices.append(row)
                if span==1300:
                    print(bg,opt,np.round(row[3:7],1),np.round(row[11:],4))
                for name in LABELS:
                    scores=contrastval[names==name]
                    central=(names==name)&np.array([float(r['z1176'])==float(r['z1360'])==0 for r in rows])
                    all_results.append([int(bg),opt,span,name,contrastval[central].item(),min(scores),max(scores)])
    if write:
        save('four_points.csv','cancel_background criterion span T1 T2 T3 T4 w1 w2 w3 w4 IR_min IR_max norm min_over_norm min_over_l1 baseline_error linear_error SD_95 bound_disjoint',choices)
        save('four_predictions.csv','cancel_background criterion span name central min max',all_results)
    print('historical within-group scales of means',np.round(SD/np.sqrt(N),2))
    return choices

if __name__=='__main__':
    select([r for r in read(OUT/'joint_21.csv') if r['state']=='ok'])
