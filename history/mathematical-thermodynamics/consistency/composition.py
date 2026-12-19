"""Composition and temperature sensitivity. No species measurements fitted."""
from itertools import product
import numpy as np
from scipy.optimize import linprog
from vapors import E,p,R,logs,models,save
from methods import SETS,HEATS,integral
from bounds import HIGH,HT,HS,TM,fusion

IX=[0,2]
A,B=959.,1007.
T0=2*A*B/(A+B)
HALF=(1/A-1/B)/2
CN=('liquid','solid')

def pure_refs():
    refs={'1987':'1987','JANAF':'JANAF','DSC':(TM,HT,p.CP_PURE)}
    for k in (1,2):
        for a,b in product([-1,1],repeat=2):
            refs[f'measured_{a*k:+}_{b*k:+}']=(TM+a*k*5,HT+b*k*HS,p.CP_PURE)
    return refs

def retained(cost,limit,check=False):
    """Max moles subject to 0<=n<=E and n.cost<=limit (can be negative)."""
    n=E.copy()
    excess=n@cost-limit
    for i in np.argsort(-cost):
        if excess<=1.e-13: break
        assert cost[i]>0
        discard=min(n[i],excess/cost[i])
        excess-=discard*cost[i]
        n[i]-=discard
    assert n@cost<=limit+1.e-10 and np.min(n)>=0
    if check:
        res=linprog(-np.ones(3),A_ub=[cost],b_ub=[limit],bounds=[(0,q) for q in E])
        assert res.success and abs(-res.fun-n.sum())<1.e-8
    return n

def direct(o,t):
    # Use a centered finite difference on both reference scales.
    def h(dt):
        return -R*t*t*(logs(o,t+dt)-logs(o,t-dt))/(2*dt)
    small=h(.005)
    assert np.max(abs(small-h(.02)))<.01
    return small

def heat_required(L,shift):
    # Relax the Na activity to its largest possible stable value; ignore
    # Na measurements entirely. Upper limits for Li and K may be at
    # different, unknown temperatures in the interval.
    excess=L-E[IX]@(np.log(HIGH[IX])+shift[IX])
    return R*max(0.,excess)/(HALF*sum(E[IX]))

def run():
    modes=models()
    temps=np.arange(A,B+1)
    shifts={t:{k:fusion(t,v)/(R*t) for k,v in pure_refs().items()} for t in [*temps,T0]}
    drift=[]
    stress=[]
    limits=[]
    for t in [*temps,T0]:
        for cp,h in product(SETS,HEATS):
            target=integral(t,SETS[cp],HEATS[h])
            for ref,sh in shifts[t].items():
                for st in CN:
                    if st=='solid' and ref!='1987':continue
                    delta=sh if st=='liquid' else np.zeros(3)
                    if t==T0:
                        limits.append([st,cp,h,ref,t,heat_required(target,delta)])
                        continue
                    ub=np.minimum(np.log(HIGH)+delta,0)
                    n=retained(-ub,-target,t in (A,983.,B) and cp=='assessment' and h=='assessment')
                    stress.append([st,cp,h,ref,t,1-n.sum(),*(n/n.sum())])
        if t==T0:continue
        for key,o in modes.items():
            base=logs(o,t)[0]
            assert max(base)<0
            for st in CN:
                delta=shifts[t]['1987'] if st=='liquid' else np.zeros(3)
                d=np.minimum(np.log(HIGH)+delta,0)-base
                assert d[1]>0 and max(d[IX])<0
                n=retained(-d,0.,t in (A,983.,B))
                best=max(d[IX])
                na_min=-best/(d[1]-best)
                assert abs(n[1]/n.sum()-na_min)<1.e-9
                drift.append([key,st,t,1-n.sum(),na_min,*d])
    save('drift_bulk.csv','standard Cp_method fusion_source pure T min_loss yLi yNa yK',stress)
    save('drift_tangent.csv','model standard T min_loss min_yNa dLi dNa dK',drift)
    save('temperature_bound.csv','standard Cp_method fusion_source pure Tmid min_max_abs_H_J_mol',limits)
    slopes=[]
    for name,o in modes.items():
        grid=np.array([direct(o,t) for t in temps])
        for i,st in enumerate(reversed(CN)):
            f=grid[:,i,:]
            slopes.append([name,st,*np.min(f,axis=0),*np.max(f,axis=0),abs(f[:,IX]).max()])
    save('partial_enthalpy.csv','model standard Li_min Na_min K_min Li_max Na_max K_max max_abs_LiK',slopes)
    for st in CN:
        central=['assessment','assessment','1987']
        print(st,'nominal drift and stress minimum')
        print([round(r[5],4) for r in stress if r[0]==st and r[1:4]==central and r[4] in (959,983,1007)])
        print(min((r[5],r[:5]) for r in stress if r[0]==st))
        print('model drift and Na minima',*[min(r[j] for r in drift if r[1]==st) for j in [3,4]])
        print('asynchronous temperature, central, stress min and largest modeled slope')
        print(next(r[-1] for r in limits if r[0]==st and r[1:4]==central),
              min(r[-1] for r in limits if r[0]==st),max(r[-1] for r in slopes if r[1]==st))
if __name__=='__main__':run()
