"""Change the H(1176) convention and interpolation without using cool data."""
import numpy as np
from vapors import save,R,OUT,read
from joint_grid import CENTER,SCALE,HREF,DATA,build,TB,TE
from curvature import contrast
from coordination import band,COLD,DS

def run():
    cases={'retained':(CENTER,SCALE,CENTER[0]),
           'absolute':(CENTER,SCALE,HREF),
           'coherent':(CENTER,np.array([float(r['coherent_scale']) for r in DATA]),HREF)}
    for tag in ['pchip','quadratic']:
        cases[tag]=(np.array([float(r['H_'+tag]) for r in DATA]),SCALE,HREF)
    header='input name n pooled_count min_D0 max_D0 center_D0 min_h max_h min_J max_J worst_fusion_error min_gap70 min_matched_gap70 max_hot'
    out=[]
    d=np.array([800.,1000.,1250.])
    w=contrast(d,d+50.,True)
    # All grid points for retained and absolute shifts; selected pilot points
    # with alternate interpolation or scales.
    for tag,(center,scales,ref) in cases.items():
        for name in ['V46_1_2','V51_1_2']:
            values=[]
            n=21 if tag in ['retained','absolute'] else 9
            for a in np.linspace(-1,1,n):
                for b in np.linspace(-1,1,n):
                    h1,h2=center+scales*[a,b]
                    hot=(h2-h1)/184
                    o=build(name,hot,h1-ref)
                    assert abs(band(o,1176.,1360.)-hot)<1.e-7
                    assert abs(o.q(TB)[1])<1.e-9 and abs(o.h(1176.)[1]/4-h1+ref)<1.e-7
                    c=band(o,884.,1083.)
                    contrast0=w@np.array([band(o,t,t+50.) for t in d])
                    values.append([c,contrast0,o.field,o.J,o.fusion(),hot])
            c,D,h,J,f,H=np.array(values).T
            if tag=='retained':
                r=next(r for r in read(OUT/'comparison.csv') if r['name']==name)
                assert np.isclose(D.min(),float(r['D0_low']))
                assert np.isclose(D.max(),float(r['D0_high']))
            out.append([tag,name,len(D),sum(abs(c-COLD)<=DS),min(D),max(D),D[len(D)//2],
                        min(h),max(h),min(J),max(J),max(abs(f-18051)),min(D)-.385*max(H),min(D-.385*H),max(H)])
            print(tag,name,np.round(out[-1][2:],3),flush=True)
    save('centering.csv',header,out)
if __name__=='__main__':run()
