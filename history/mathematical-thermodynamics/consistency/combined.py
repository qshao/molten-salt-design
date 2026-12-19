"""Aggregate the 14 model families and uncertainty-sensitive contrast tests."""
import numpy as np
from vapors import read,OUT,save
from window_design import CP,SE,COLD,DS,array,LABELS,levels
from curvature import contrast
from joint_grid import CENTER,SCALE

def run():
    grid=[r for r in read(OUT/'joint_21.csv') if r['state']=='ok']
    extra=read(OUT/'independent.csv')
    assert len(extra)==1323 and all(r['n_roots']=='1' for r in extra)
    low=np.array([800.,1000.,1250.])
    w=contrast(low,low+50,True)
    H=levels(grid,np.r_[low,low+50])
    D=(H[:,3:]-H[:,:3])/50@w
    for r,d in zip(grid,D):r['D0']=d
    for r in extra:
        r['name']='independent'+r['m']
        assert float(r['ratio'])<70 and float(r['D0'])<=.385*float(r['hot'])
    tags=LABELS+['independent0.5','independent1','independent2']
    lookup={(r['i'],r['j']):r for r in grid if r['name']=='inverse'}
    rows=[]
    stats=[]
    for name in tags:
        cases=[r for r in grid+extra if r['name']==name]
        ctr=next(r for r in cases if r['i']==r['j']=='10')
        base=[lookup[r['i'],r['j']] for r in cases]
        direct=abs(array(cases,'direct_Cp')-CP)<=SE
        pooled=abs(array(cases,'pooled_excess')-COLD)<=DS
        fusion=abs(array(cases,'h_fus')-18051)
        better=fusion<abs(array(base,'h_fus')-18051)-1.e-6
        def wins(f,g):
            return (array(cases,f)<array(base,f)-1.e-7)&(array(cases,g)<array(base,g)-1.e-7)
        phi=wins('phi_rms','phi_max')
        h=wins('H_rms','H_max')
        D0=array(cases,'D0')
        rows.append([name,len(cases),sum(direct),sum(pooled),sum(direct&pooled),sum(better),sum(phi),sum(h),sum(h&phi),
                     *[float(ctr[f]) for f in 'h_fus phi_rms phi_max H_rms H_max pooled_excess direct_Cp D0'.split()],
                     D0.min(),D0.max(),min(D0-.385*array(cases,'hot')),np.median(fusion),max(fusion)])
        for field in 'phi_rms phi_max H_rms H_max h_fus D0 pooled_excess direct_Cp ANL_K db_rms db_max max_drop2K tmax'.split():
            data=array(cases,field)
            stats.append([name,field,len(data),min(data),np.median(data),max(data),ctr[field]])
    save('comparison.csv','name count direct pooled both closer_fusion better_phase better_H better_phase_H Hfus phi_rms phi_max H_rms H_max pooled_excess direct_Cp D0 D0_low D0_high min_over_bound median_fusion_error worst_fusion_error',rows)
    save('comparison_ranges.csv','name metric n min median max center',stats)
    scores=[r for r in rows if r[0] in ['V46_1_2','V51_1_2']]
    minD=min(r[17] for r in scores)
    Cmax=(np.diff(CENTER)[0]+sum(SCALE))/184
    budget=[]
    for tag,b in [('inverse',0.),('q1',.083),('q32',.286),('q70',.385)]:
        gap=minD-b*Cmax
        coef=w@(low+25-1000)
        budget.append([tag,b*Cmax,minD,gap,gap/abs(w).sum(),gap/abs(w).sum()/2,
                       gap/np.linalg.norm(w)/1.96,gap/abs(coef),gap/(abs(coef)*2)])
    save('tolerances.csv','hypothesis upper spectral_min gap bound_one_side bound_disjoint SD95_one_side slope_one_side slope_disjoint',budget)
    print('All central and stress comparisons',len(grid)+len(extra))
    print('bands',np.round([r[1:] for r in budget],4))
if __name__=='__main__':run()
