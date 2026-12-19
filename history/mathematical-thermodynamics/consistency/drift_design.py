"""Worst-case linear separation including bounded common slope errors."""
import numpy as np
from scipy.optimize import linprog
from window_design import levels,GROUPS
from vapors import save,read,OUT

def optimize(C,t,degree=0,slope=0.):
    n=C.shape[1]
    delta=t[:-1]+25-1000
    inv=1.e6/(t[:-1]*t[1:])
    eq=[np.r_[np.ones(n),np.zeros(n),0],np.r_[np.zeros(n),np.ones(n),0]]
    for v in [inv]+[(delta/100)**j for j in range(1,degree+1)]:
        eq.append(np.r_[v,-v,0])
    # Two signs implement the worst possible relative drift between hypotheses.
    X=np.r_[C+delta*slope,C-delta*slope]
    res=linprog(np.r_[np.zeros(2*n),-1],A_ub=np.c_[-X,X,np.ones(len(X))],
                b_ub=np.zeros(len(X)),A_eq=eq,b_eq=np.r_[1.,1.,np.zeros(len(eq)-2)],
                bounds=[(0,None)]*(2*n)+[(None,None)])
    assert res.success
    w=res.x[:n]-res.x[n:2*n]
    assert abs(w.sum())<1.e-7 and abs(w@inv)<1.e-7
    assert abs(min(X@w)+res.fun)<1.e-6
    return [-res.fun,abs(w@delta),min(C@w),max(C@w),*w]

def run():
    cases=[r for r in read(OUT/'joint_21.csv') if r['name'] in GROUPS['two_IR']]
    t=np.arange(800.,1301.,50.)
    C=np.diff(levels(cases,t),axis=1)/50
    rows=[]
    for limit in [0,.001,.002,.005,.01,.015,.02,.025,.03,.04,.05,.06]:
        rows.append([0,limit,*optimize(C,t,0,limit)])
    for degree in [1,2]:
        rows.append([degree,0,*optimize(C,t,degree,0)])
    save('drift_design.csv','cancel_degree relative_slope_limit separation slope_response clean_min clean_max '+' '.join('w%d'%x for x in t[:-1]),rows)
    print(np.round(np.array(rows)[:,:5],4))
if __name__=='__main__':run()
