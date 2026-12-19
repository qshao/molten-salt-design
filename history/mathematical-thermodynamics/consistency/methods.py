"""Independent calorimetry and activity stress cases. No averaging across methods."""
from itertools import product
import numpy as np
from scipy.optimize import linprog
from vapors import E,TE,p,R,save,models,logs
from bounds import HIGH,LOW,cp_l,cp_s,integrate,nearest,anchors,fusion,HT,HS,TM

MASS=E@p.MASS
SETS={'assessment':None,'ANL2021':1.644,'DSC_low':1.61,'DSC':1.79,'DSC_high':1.97,
      'MDSC_low':2.12,'MDSC':2.25,'MDSC_high':2.38}
HEATS={'Powers':399*MASS,'assessment':18051.,'plus10':18051*1.1}
def integral(t,cp,h,ss=True):
    a,b=anchors() if ss else (0.,0.)
    c=integrate(t,lambda u:(cp_l(u) if cp is None else cp*MASS)-cp_s(u))
    return a-((h+b)*(1/TE-1/t)+c)/R

def independent_lp(target,cap):
    # Components of u are log activities. Minimize d with lower-d <= u <= upper+d.
    eye=np.eye(3)
    mat=np.column_stack((np.r_[eye,-eye],-np.ones(6)))
    rhs=np.r_[np.log(HIGH),-np.log(LOW)]
    res=linprog([0.,0.,0.,1.],A_ub=mat,b_ub=rhs,A_eq=[[*E,0.]],b_eq=[target],
                bounds=[(None,v) for v in cap]+[(0.,None)],method='highs')
    assert res.success
    return res.x

def run():
    refs={'1987':'1987','JANAF':'JANAF','DSC':(TM,HT,p.CP_PURE)}
    for k in [1,2]:
        for a,b in product([-1,1],repeat=2):
            refs[f'measured_{a*k:+}_{b*k:+}']=(TM+a*k*5,HT+b*k*HS,p.CP_PURE)
    rows=[]
    for t in np.arange(959.,1008.):
        shifts={k:fusion(t,v)/(R*t) for k,v in refs.items()}
        for method,cp in SETS.items():
            for source,latent in HEATS.items():
                total=integral(t,cp,latent)
                for name,v in shifts.items():
                    target=total-E@v
                    d=nearest(target,np.log(HIGH),-v)
                    if t in [959,983,1007] and name in ['1987','JANAF']:
                        assert abs(independent_lp(target,-v)[-1]-d)<1.e-7
                    rows.append([t,method,source,name,total,target,np.exp(d),np.exp(-v[1])])
    save('method_stress.csv','T Cp_method fusion_source pure weighted_solid weighted_liquid min_factor Na_cap',rows)
    for label in SETS:
        sub=[r for r in rows if r[1]==label]
        print(label,'at 983 K, lowest 1987 and assessment, lowest of all',*[round(min((r[6] for r in sub if cond(r))),3)
           for cond in [lambda r:r[2]=='assessment' and r[3]=='1987' and r[0]==983,
                        lambda r:r[2]=='assessment' and r[3]=='1987',lambda r:True]])
    print('smallest',min(rows,key=lambda r:r[6]))
    scores=[]
    for key,m in models().items():
        for a,b in [(813.15,973.15),(823.15,973.15)]:
            grid=np.linspace(a,b,101)
            q=np.array([(E@p.CP_PURE+p.PAIRS@m.cp(t))/MASS for t in grid])
            mean=np.trapezoid(q,grid)/(b-a)
            scores.append([key,a,b,mean,min(q),max(q),mean-1.79,mean-2.25])
    save('cp_methods.csv','model T1 T2 mean min max err_DSC err_MDSC',scores)
    print('Cp ranges', min(r[3] for r in scores),max(r[3] for r in scores))
if __name__=='__main__':
    run()
