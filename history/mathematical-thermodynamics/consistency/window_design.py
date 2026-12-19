"""Equimolar LiF-KF design using only slopes, computed on the full stress grid."""
import numpy as np
from scipy.optimize import linprog
from vapors import R,read,OUT,save
from joint_grid import LABELS,PEAKS,modes,LI,KF,BASE
from matched import T,H,SD,fit
from coordination import COLD,DS
CP,SE,A=fit(T,H,SD**-2)
GROUPS={'closed1':['closed1'],'closed2':['closed2'],
        'two_IR':['V46_1_2','V51_1_2'],
        'one_order':[key for key in LABELS if '_1_' in key]+['closed1'],
        'two_order':[key for key in LABELS if '_2_' in key]+['closed2'],
        'all_others':LABELS[1:]}

def array(rows,k):
    return np.array([float(r[k]) for r in rows])

def levels(rows,ts):
    """Vectorized positive branch, per formula unit. Arbitrary additive H."""
    out=np.zeros((len(rows),len(ts)))
    names=np.array([r['name'] for r in rows])
    field,J,hot=[array(rows,k)[:,None] for k in ['h','J','hot']]
    for key in LABELS:
        ix=names==key
        if not ix.any():continue
        if key=='inverse':
            out[ix]=-hot[ix]*1176*1360/ts
            continue
        if key.startswith('closed'):
            m=int(key[-1])
            vib=0
        else:
            tag,m,n=key.split('_')
            m=int(m)
            waves=[*PEAKS[tag],LI[0],KF[0]]
            vib=np.array([modes(waves,t,int(n))[1] for t in ts])
        a,b=field[ix],J[ix]
        top=np.ones((len(a),len(ts)))
        bot=np.zeros_like(top)
        for _ in range(49):
            z=(top+bot)/2
            lower=z<np.tanh((a+b*z)/ts)
            top=np.where(lower,top,z)
            bot=np.where(lower,z,bot)
        assert np.max(abs(z-np.tanh((a+b*z)/ts)))<1.e-10
        assert np.all(ts>b*(1-z*z))
        out[ix]=-m*R*(a*z+.5*b*z*z)+vib
    return out

def discriminant(X,Y):
    """Maximize worst-case signed offset-free gap. Both sides can move independently."""
    n=X.shape[1]
    # w = u-v, sum u = sum v = 1. Require Xw>=a, Yw<=b. Maximize a-b.
    j=np.r_[np.zeros(2*n),-1.,1.]
    GX=np.c_[-X,X,np.ones(len(X)),np.zeros(len(X))]
    GY=np.c_[Y,-Y,np.zeros(len(Y)),-np.ones(len(Y))]
    eq=np.zeros((2,2*n+2));eq[0,:n]=1;eq[1,n:2*n]=1
    res=linprog(j,A_ub=np.r_[GX,GY],b_ub=np.zeros(len(X)+len(Y)),
                A_eq=eq,b_eq=np.ones(2),bounds=[(0,None)]*(2*n)+[(None,None)]*2)
    assert res.success
    w=res.x[:n]-res.x[n:2*n]
    assert abs(w.sum())<1.e-9 and abs(w).sum()<=2.000001
    assert abs(min(X@w)-max(Y@w)+res.fun)<1.e-6
    return w,-res.fun

def score(rows,write=True):
    # Mean Cp over fixed adjacent 50 K windows. No overlap except boundaries.
    edges=np.arange(800.,1301.,50.)
    ts=np.r_[edges,T,1025.,1075.,884.,1083.,1176.,1360.]
    mat=levels(rows,ts)
    n=len(edges)
    windows=np.diff(mat[:,:n],axis=1)/50
    direct=mat[:,n:n+len(T)]@A+BASE
    early=windows[:,0]-(mat[:,-5]-mat[:,-6])/50
    cool=(mat[:,-3]-mat[:,-4])/199
    hot=(mat[:,-1]-mat[:,-2])/184
    for vector,k in [(direct,'direct_Cp'),(early,'window_diff'),(cool,'pooled_excess'),(hot,'hot')]:
        assert np.max(abs(vector-array(rows,k)))<1.e-6,k
    names=np.array([r['name'] for r in rows])
    ok1=abs(direct-CP)<=SE
    ok2=abs(cool-COLD)<=DS
    good={'all':np.ones(len(rows),dtype=bool),'direct':ok1,'joint':ok1&ok2}
    designs=[]
    comparisons=[]
    scores=[]
    for key in LABELS:
        keep=names==key
        ctr=keep&(array(rows,'z1176')==0)&(array(rows,'z1360')==0)
        for i,t in enumerate(edges[:-1]):
            f=windows[keep,i]
            scores.append([key,t,t+50,windows[ctr,i].item(),f.min(),f.max()])
    for filt,mask in good.items():
        left=(names=='inverse')&mask
        for key,group in GROUPS.items():
            right=np.isin(names,group)&mask
            if not left.any() or not right.any():continue
            X,Y=windows[left],windows[right]
            w,gap=discriminant(X,Y)
            D0=early[left].min()-early[right].max()
            gaps=[]
            for a in range(len(edges)-2):
                for b in range(a+1,len(edges)-1):
                    x=X[:,a]-X[:,b]
                    y=Y[:,a]-Y[:,b]
                    sep=max(x.min()-y.max(),y.min()-x.max())
                    gaps.append((sep,edges[a],edges[b],x.min(),x.max(),y.min(),y.max()))
            best=max(gaps)
            assert gap+1.e-6>=best[0]
            designs.append([filt,key,len(X),len(Y),D0,*best,gap,*w])
            if filt=='all':print(key, np.round([D0,*best,gap],3),np.round(w,2))
            for a in [4,5,6,7,8,9]:
                # A simple normalized contrast which cancels a shared amplitude.
                ratio1=X[:,0]/X[:,a]
                ratio2=Y[:,0]/Y[:,a]
                comparisons.append([filt,key,edges[a],ratio1.min(),ratio1.max(),ratio2.min(),ratio2.max()])
    d=[]
    for row,z in zip(rows,mat[:,n:n+len(T)]):
        y=z+BASE*T-H
        e=y-np.average(y,weights=SD**-2)
        d.append([row['name'],row['i'],row['j'],np.sqrt(np.mean(e**2)),max(abs(e)),
                  np.sqrt(np.mean((e/SD)**2)),max(abs(e/SD))])
    if write:
        save('drop_errors.csv','name i j rms worst scaled_rms scaled_worst',d)
        save('windows.csv','name T1 T2 center min max',scores)
        save('window_ratios.csv','filter challenger second ratio_ref_lo ratio_ref_hi ratio_alt_lo ratio_alt_hi',comparisons)
        save('design.csv','filter challenger n_ref n_alt old_gap best_gap first second ref_lo ref_hi alt_lo alt_hi linear_gap '+' '.join('w%d'%t for t in edges[:-1]),designs)
    return windows,designs

if __name__=='__main__':
    score([r for r in read(OUT/'joint_21.csv') if r['state']=='ok'])
