"""Gas energy scale, standard pressures, rounding, and upper feasibility tests."""
import numpy as np
from scipy.optimize import brentq,least_squares
from envelope import bulk,coefficients,convex_min,vertices,data,NU,STRESS
from exchange import ENERGY,WEIGHTS,STOICH,exchange
from vapors import read,save,R,g,P0,reference,E,HERE

def coeff(t,choice='JANAF',energy='totals'):
    v=coefficients(t,'MP2')
    if choice=='Capelli':
        delta=(g(23,t,True)-g(23,t))/(R*t)
        # LiF liquid fits extrapolated below 1121 K.
        v[0]=np.exp(25.893-28064/t-delta)
        new=np.exp(24.886-27707/t-2*delta)
        v[6:8]*=np.sqrt(new/v[3])
        v[3]=new
    if energy=='rounded':
        # Sensitivity to an ambiguity in the printed/OCR dimer energy column.
        printed=np.array([262,264,231,271,263,251])*1000
        v[6:]*=np.exp((WEIGHTS@(printed+ENERGY['MP2']))/(R*t))
    return v

def scale(src,W):
    if src=='effusion':
        return W/10**(3*5/576.)
    # Every tabulated pressure is printed to one decimal Pa.
    # Also allow an illustrative 15% high offset, not an error bar.
    pt=1/W.max(axis=1)*2
    return W*(pt/((pt+.05)*1.15))[:,None]

def run():
    sens=[]
    limits=[]
    for src,t,W in data():
        for label,method,latent in STRESS:
            L,cap=bulk(t,method,latent)
            for choice in ['JANAF','Capelli']:
                for energy in ['totals','rounded']:
                    v=coeff(t,choice,energy)
                    for rescale in [False,True]:
                        mat=scale(src,W) if rescale else W
                        lower,upper,y,dual=convex_min(mat*v,L,cap)
                        # Single-term lower bound analytic over all allowed activities.
                        single=v[7]*np.exp(min(vertices(L,cap)@NU[7]))*max(mat[:,7])
                        assert single<=lower+1.e-4
                        sens.append([src,t,label,choice,energy,int(rescale),lower,upper,single])
                        if label=='central' and (energy,choice)==('totals','JANAF'):
                            # Largest possible K_LiK with all other gas coefficients fixed.
                            # Also let every other mixed term vanish.
                            for relax in [False,True]:
                                trial=v.copy()
                                if relax:trial[[6,8]]=0.
                                K=exchange(t,'MP2')[1]
                                def test(q):
                                    trial[7]=v[7]*q/K
                                    return convex_min(mat*trial,L,cap)[0]-1
                                if test(0)>0:
                                    critical,shift=np.nan,np.nan
                                else:
                                    critical=brentq(test,0.,1.e4)
                                    shift=R*t*np.log(K/critical)/1000
                                limits.append([src,t,int(rescale),int(relax),K,critical,shift])
    save('gas_stress.csv','source T heat gas energy high_signal min_lower min_upper single_LiK',sens)
    save('gas_limits.csv','source T high_signal omit_other_mixed K_LiK largest_K delta_G_kJmol',limits)
    for src,t,W in data():
        group=[r for r in sens if r[1]==t]
        print(t,'lowest central with high readings, lowest all',*[round(min(r[6] for r in group if a or r[2]=='central'),3) for a in [False,True]])
        print('limits',np.round([r[5:] for r in limits if r[1]==t and r[3]==1],3))
    print('largest bound separation',max(r[7]/r[6]-1 for r in sens))
if __name__=='__main__':run()
