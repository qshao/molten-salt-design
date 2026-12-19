"""Reference and activity bounds. No activity or pressure is fitted."""
from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from vapors import E,TE,p,R,MELT,COND,g,save
from activity_audit import HIGH,LOW,SH,cp_s,cp_l,integrate

# Ocádiz-Flores et al., end-member DSC. Independent variations are stress tests.
TM=np.array([1118.,1268.,1129.])
HT=np.array([25.9,33.9,27.8])*1e3
HS=np.array([2.1,2.8,2.3])*1e3

def solid(i,u):
    return SH[i+int(i==2 and u>900)]@np.array([(u/1000)**a for a in [0,1,2,3,-2]])

def fusion(t,ref):
    if ref=='1987':
        return p.f.fusion(t)
    if ref=='JANAF':
        return np.array([g(n,t,True)-g(n,t) for n in COND])
    mt,dh,cl=ref
    data=[]
    for i in range(3):
        result=quad(lambda u:(cl[i]-solid(i,u))*(1-t/u),t,mt[i],
                    points=[900] if t<900 else [])[0]
        data.append(dh[i]*(1-t/mt[i])-result)
    return np.array(data)

def anchors():
    u=np.exp(-18895/R/TE)
    v=(1-u)*np.exp(-24770/R/TE)
    kf=E[2]/(1-v)
    na=(E[1]-kf*v)/(1-u)
    return E@np.log([1,1-u,1-v]),na*u*18895+kf*v*24770

def weighted(t,h=18051,cp_scale=1.,ss=True):
    le,corr=anchors() if ss else (0.,0.)
    return le-((h+corr)*(1/TE-1/t)+integrate(t,lambda u:cp_scale*cp_l(u)-cp_s(u)))/R

def nearest(target,upper,caps):
    # Smallest symmetric multiplier on the original box in component log space
    # allowing the weighted mean and all solid stability inequalities.
    lo=np.log(LOW)
    def ok(d):
        return min(np.min(caps-lo+d),E@np.minimum(upper+d,caps)-target,target-E@(lo-d))
    if ok(0)>=0:return 0.
    return brentq(ok,0.,8.)

def compute():
    refs={'1987':'1987','JANAF':'JANAF','DSC':(TM,HT,p.CP_PURE)}
    for k in [1,2]:
        refs[f'low{k}']=(TM-5*k,HT-k*HS,p.CP_PURE)
        refs[f'high{k}']=(TM+5*k,HT+k*HS,p.CP_PURE)
    scenarios={'central':(18051,1.),'high':(18051*1.1,1.1),'low':(18051*.9,.9)}
    out=[]
    for t in np.arange(959.,1008.):
        for name,(hf,cp) in scenarios.items():
            expected=weighted(t,hf,cp)
            for tag,ref in refs.items():
                shift=fusion(t,ref)/(R*t)
                for st in ['liquid','solid']:
                    caps=-shift if st=='liquid' else np.zeros(3)
                    target=expected+E@caps
                    upper=np.log(HIGH)
                    residual=target-E@upper
                    # Allow Na to be anywhere up to saturation. Increase the
                    # Li and K maxima together until the bulk equality holds.
                    lk_gap=(target-E[[0,2]]@upper[[0,2]]-E[1]*caps[1])/(1-E[1])
                    min_factor=np.exp(nearest(target,upper,caps))
                    if tag=='1987' and name=='central':
                        assert abs(np.exp(lk_gap)-min_factor)<1.e-7
                    out.append([t,name,tag,st,*np.exp(caps),target,np.exp(residual),
                                np.exp(lk_gap),min_factor,*np.exp(np.minimum(caps,upper+np.log(min_factor)))])
    save('bounds.csv','T bulk pure standard Li_max Na_max K_max mean_log raw_factor LK_factor min_factor Li_upper_at_min Na_upper_at_min K_upper_at_min',out)
    return out

if __name__=='__main__':
    rows=compute()
    for tag in ['1987','JANAF','low1','low2','high2']:
        f=[r for r in rows if r[2]==tag and r[3]=='liquid' and r[1]=='central']
        print(tag,np.round([f[0][5],f[-1][5],min(r[10] for r in f),f[24][10],max(r[10] for r in f)],4))
    for st in ['liquid','solid']:
        print(st,min((r[10],r[:3]) for r in rows if r[3]==st))
