"""Screen the ideal-gas response under positive monomer and dimer signals."""
import numpy as np
from vapors import SALTS,reference,models,logs,p_gas,P0,ornl,save,R,p,metrics

def run():
    baseline=models()['inverse_square']
    # Rounded natural log fits, over pure salt (Dawar et al.).
    slopes=np.array([33415,31546,26496])
    ints=np.array([31.4,28.3,27.2])
    lo=[954,1012,940]
    hi=[1029,1080,973]
    rows=[]
    for i,name in enumerate(SALTS):
        for t in np.arange(lo[i],hi[i]+1,dtype=float):
            a,K=reference(t)
            b=K[i]*a[i]**2/P0
            obs=np.exp(ints[i]-slopes[i]/t)
            rows.append([name,t,obs,a[i],b,obs/a[i],obs/(a[i]+b),(obs-a[i])/b])
    save('pure_response.csv','salt T measured_fit_Pa mono_Pa dimer_Pa obs_over_monomer obs_over_sum dimer_response_needed',rows)
    for i,name in enumerate(SALTS):
        arr=np.array([r[2:] for r in rows if r[0]==name])
        print(name,'min, max fit / mono, fit / sum, coefficient')
        print(np.round([arr.min(axis=0)[-3:],arr.max(axis=0)[-3:]],4))
    out=[]
    for t in np.arange(959.,971.):
        a,K=reference(t)
        b=K*a**2/P0
        pure=np.exp(ints[0]-slopes[0]/t)
        mix=np.exp(19.9-23628/t)
        mono,dimer=p_gas(baseline,t)
        beta=(pure-a[0])/b[0]
        pred=mono[0]+beta*dimer[0]
        # If ideal monomer + dimer with any nonnegative response weights,
        # the mixture / pure ratio lies between a_s^2 and a_s.
        rel=mono[0]/a[0]
        obs_ratio=mix/pure
        beta_ratio=(rel-obs_ratio)*a[0]/(b[0]*(obs_ratio-rel**2))
        out.append([t,pure,mix,a[0],mono[0],b[0],dimer[0],beta,(mix-mono[0])/dimer[0],
                    pred,mix/pred,obs_ratio,rel**2,rel,beta_ratio,(a[0]+beta_ratio*b[0])/pure,
                    mix/a[0]*np.exp(-p.f.fusion(t)[0]/(R*t))])
    save('Li_pressure.csv','T pure_fit mix_fit pure_mono mix_mono pure_dimer mix_dimer beta_pure beta_mix predicted_mix obs_over_pred ratio min_ratio max_ratio beta_ratio implied_pure_factor implied_liquid_activity_mono',out)
    print('970 K', np.round(out[-1],5))
    vals=[]
    for t,point in zip(*ornl()):
        a,K=reference(t)
        b=K*a*a/P0
        # Independent second gas association estimate from liquid pressure fits
        # of Capelli et al. as reproduced in Table 6 of Tosolin et al.
        press=np.exp(np.array([25.893,24.886,19.305])-np.array([28064.,27707.,24566.])/t)
        k_alt=press[1]*P0/press[0]**2
        k_obs=point[3]*P0/point[0]**2
        # Pixel placement scenario. ±3 px vertical center errors independently.
        f=10**(5*3/576.)
        lo=k_obs/K[0]/f**3
        hi=k_obs/K[0]*f**3
        vals.append([t,k_obs,K[0],k_alt,k_obs/K[0],k_obs/k_alt,lo,hi,
                     point[1]/a[1],point[1]/(a[1]+b[1]),point[0]/press[0],
                     np.sqrt(point[-1]/press[1])])
    save('gas_sensitivity.csv','T K_app K_nist K_alt ratio_nist ratio_alt pixel_low pixel_high Na_mono_ratio Na_sum_ratio Li_alt_mono_act Li_alt_dimer_act',vals)
    print('ratios NIST, alt, pixel range, Na mono & sum ratios',np.round(np.array(vals)[:,4:10],3))
if __name__=='__main__':
    run()
