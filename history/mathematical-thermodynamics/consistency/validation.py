"""Cross-check molecular algebra, units, bulk reference integration and activity bounds."""
import numpy as np
from scipy.constants import atomic_mass
from exchange import (h,k,c,STOICH,MASS,EH,WEIGHTS,M,I,S,F,ENERGY,THETA,exchange,
                      p,R,read,save,HERE,reference,P0,transport,pressure)
from envelope import bulk,NU,vertices,coefficients,data
from bounds import weighted,anchors
from vapors import TE,E,COND,g,OUT
from methods import independent_lp
from composition import retained
from scipy.integrate import quad
from scipy.optimize import linprog

monE=np.array([-107.183491,-261.621670,-699.025396])*EH
bonds=np.array([1.5733,1.9401,2.1903])
vib=h*c*100/k*np.array([921.1,551.7,446.5])
def lq(t,m):
    return 1.5*np.log(2*np.pi*m*atomic_mass*k*t/h**2)+np.log(k*t/P0)
def modes(theta,t):
    return -theta/(2*t)-np.log(-np.expm1(-theta/t))
def assoc(t):
    b=8*np.pi*np.pi*k*t/h**2*atomic_mass*1.e-20
    mu=(p.MASS-F)*F/p.MASS
    lm=lq(t,p.MASS)+np.log(mu*bonds**2*b)+modes(vib,t)
    ld=lq(t,M)+np.log(np.sqrt(np.pi)*b**1.5*I/S)+modes(THETA,t).sum(axis=1)
    w=np.r_[np.eye(3)*2,STOICH]
    return np.exp((w@monE-ENERGY['MP2'])/R/t+ld-w@lm)

def check():
    assert np.allclose(MASS,NU@p.MASS)
    assert np.allclose(transport(np.arange(9.)),NU.T@np.arange(9.))
    assert np.allclose(MASS@np.arange(9.),p.MASS@transport(np.arange(9.)))
    rows=[]
    for src,t,W in data():
        a,k0=reference(t,'solid')
        v=assoc(t)
        mix=np.exp(WEIGHTS@np.log(v))
        assert np.allclose(mix,exchange(t,'MP2'),rtol=1.e-9)
        # Verify stability caps and the direct integrated expression at each temperature.
        L,cap=bulk(t)
        assert max(cap)<=0 and abs(L-weighted(t))<.002
        assert np.allclose(vertices(L,cap)@E,L)
        assert np.allclose(coefficients(t,'MP2')[:3]*np.exp(cap),reference(t)[0])
        assert np.allclose(pressure(a,k0*a*a/P0,t,'MP2'),coefficients(t,'MP2'))
        rows.append([t,*mix,*(v[:3]/k0),L,weighted(t)])
    save('gas_crosscheck.csv','T LiNa LiK NaK KLi_over_JANAF KNa_over_JANAF KK_over_JANAF bulk_JANAF bulk_Sh',rows)
    for row in read(OUT/'bounds.csv')[::19]:
        L=float(row['mean_log'])
        cap=np.log([float(row[i+'_max']) for i in ['Li','Na','K']])
        assert abs(independent_lp(L,cap)[-1]-np.log(float(row['min_factor'])))<1.e-7
    rng=np.random.default_rng(402)
    for i in range(50):
        cost=rng.normal(size=3)
        limit=rng.random()
        retained(cost,limit,True)
    # Exact entropy and hot input checks are in the main grid code.
    print('Independent molecular exchange, stability, mass balances and activity LP checks passed.')
    print('MP2 homoassociation vs JANAF at 1000 K',np.round(rows[3][4:7],5))
if __name__=='__main__':check()
