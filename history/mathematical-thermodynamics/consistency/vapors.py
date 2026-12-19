"""FLiNaK reference vapor calculations. T in K, pressures in Pa."""
import csv
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicHermiteSpline
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'ordering'))
from activity_audit import models,logs,R,p,E,TE

P0=1e5 # bar standard
SALTS=('LiF','NaF','KF')
MONO=(24,36,20)
DIMER=(71,82,69)
COND=(23,35,19)
MELT=np.array([1121.30,1269.,1131.])
OUT=HERE/'results'
OUT.mkdir(exist_ok=True)
def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))
def save(name,columns,data):
    with (OUT/name).open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(columns.split())
        writer.writerows(data)
def metrics(err):
    return np.sqrt(np.mean(np.square(err))),np.max(np.abs(err))

@lru_cache(None)
def spline(no,liquid=False):
    rows=[row for row in read(HERE/'inputs/janaf.csv') if int(row['table'][2:])==no]
    x=np.array([[float(row[k]) for k in list(row)[1:]] for row in rows])
    if no in COND:
        idx=np.flatnonzero(np.diff(x[:,0])==0)
        assert len(idx)==1
        x=x[idx[0]+1:] if liquid else x[:idx[0]+1]
    T,cp,s,h,h0=x.T
    return CubicHermiteSpline(T,h+h0-T*s,-s,extrapolate=False)

def g(no,t,liquid=False):
    f=spline(no,liquid)
    g0=f(t)
    if np.isfinite(g0): return float(g0)
    if no not in COND or not (700<=t<=1400):
        raise ValueError((no,t))
    # Extension of the liquid below Tm or crystal above Tm by constant Cp.
    tm=MELT[COND.index(no)]
    cp=float(next(row['Cp_J_mol_K'] for row in
                  (reversed(read(HERE/'inputs/janaf.csv')) if liquid else read(HERE/'inputs/janaf.csv'))
                  if int(row['table'][2:])==no and float(row['T_K'])==tm))
    return float(f(tm)+(t-tm)*f(tm,1)+cp*((t-tm)-t*np.log(t/tm)))

def reference(t,mode='stable'):
    """Return solid/liquid reference vapor pressures and gas association constants."""
    flags={'stable':(t>=MELT),'solid':[False]*3,'liquid':[True]*3}[mode]
    cond=np.array([g(no,t,liq) for no,liq in zip(COND,flags)])
    gas=np.array([g(no,t) for no in MONO])
    dimer=np.array([g(no,t) for no in DIMER])
    mono=P0*np.exp((cond-gas)/(R*t))
    K=np.exp((2*gas-dimer)/(R*t))
    return mono,K

def p_gas(m,t,standard='stable'):
    mon,K=reference(t,standard)
    s,l=logs(m,t)
    act={'stable':np.where(t>=MELT,l,s),'solid':s,'liquid':l}[standard]
    a=mon*np.exp(act)
    return a,K*a*a/P0

def ornl():
    records=read(HERE/'inputs/ornl_figure6.csv')
    temp=np.array([float(x['T_C']) for x in records])+273.15
    bases=np.array([list(x.values())[1:] for x in records],float)
    # Open triangle measured height about 42 px. Use midpoint of the box.
    y=bases-21
    return temp,101325.*10**(-3-(y-37.5)*5/576.)

def run():
    ts,points=ornl()
    mon0,K0=reference(1000.)
    assert np.allclose(mon0,1.e5*np.exp(-1e3*np.array([118.964,126.082,89.830])/(R*1000)),rtol=.00025)
    assert abs(P0*np.exp((2*g(23,1000)-g(71,1000))/(R*1000))/(K0[0]*mon0[0]**2/P0)-1)<1e-8
    tables=[]
    for t in np.unique(np.r_[ts,[959.,970.,983.,1000.,1007.]]):
        mono,K=reference(t)
        for i,salt in enumerate(SALTS):
            tables.append([salt,t,'solid' if t<MELT[i] else 'liquid',mono[i],K[i],K[i]*mono[i]**2/P0,
                           g(COND[i],t,True)-g(COND[i],t),p.f.fusion(t)[i]])
    save('references.csv','salt T reference mono_Pa Kdimer dimer_Pa dG_fus_nist dG_fus_model',tables)
    obs=[]
    for t,point in zip(ts,points):
        mon,K=reference(t)
        ps=point[:3]
        calc=K[0]*ps[0]**2/P0
        obs.append([t,*point,point[1]/point[0],point[2]/point[0],point[3]/point[0],
                    *list(ps/mon),np.sqrt(point[-1]*P0/K[0])/mon[0],calc,point[-1]/calc,
                    R*t*np.log(calc/point[-1])])
    save('ornl_checks.csv','T LiF_Pa NaF_Pa KF_Pa Li2F2_Pa Na_Li K_Li dimer_Li Li_act Na_act K_act Li_dimer_act dimer_eq_Pa dimer_factor dG_shift_J_mol',obs)
    rows=[]
    summary=[]
    for key,m in models().items():
        logs4=[]
        flux=[]
        for t,point in zip(ts,points):
            a,b=p_gas(m,t)
            pred=np.r_[a,b[0]]
            y=np.log(pred/point)
            logs4.append(y)
            flux.append(np.log((np.sqrt(np.r_[p.MASS,2*p.MASS[0]])@pred)/(np.sqrt(np.r_[p.MASS,2*p.MASS[0]])@point)))
            rows.append([key,t,*pred,b[1],b[2],*y,flux[-1]])
        summary.append([key,*metrics(logs4),*metrics(flux),*np.sqrt(np.mean(np.square(logs4),axis=0))])
    save('ornl_predictions.csv','model T LiF_Pa NaF_Pa KF_Pa Li2F2_Pa Na2F2_Pa K2F2_Pa lnLi lnNa lnK lnD ln_flux_ratio',rows)
    save('ornl_errors.csv','model log_RMS log_max flux_RMS flux_max Li_RMS Na_RMS K_RMS dimer_RMS',summary)
    print('T, measured P, ratios, apparent activities, equilibrium dimer P, ratio, shift')
    print(np.round(obs,4))
    print('inverse-square vapor predictions and errors')
    for r in rows[:3]:print(np.round(r[1:],4))
    print('log rms, max, flux rms,max per vapor',summary[0])
if __name__=='__main__':
    run()
