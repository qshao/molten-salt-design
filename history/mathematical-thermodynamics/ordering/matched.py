"""Fixed-composition audit, with sensitivity to the observation operator.

From this directory run python matched.py. Input sources in matched.tex.
"""
from joint_test import model_set, p, write, mixing, Joint, OUT
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import t as student

# Beilmann dissertation, Table 3.3, equimolar LiF-KF.
# T, mean H(T)-H(298 K), standard deviation of drops, n
DATA = np.array([
    [884.5,55401.02,1755.62,10],
    [909.2,60203.97,3272.61,8],
    [934.1,61230.67,3257.18,8],
    [959.0,62609.14,4320.06,8],
    [983.9,64637.25,4438.66,10],
    [1008.8,63934.57,3770.73,12],
    [1033.6,70087.33,6002.85,6],
    [1058.5,70369.88,4353.86,8],
    [1083.2,71022.81,2463.05,10]])
T,H,SD,N=DATA.T
BASE=(p.CP_PURE[0]+p.CP_PURE[2])/2
HOT_T=np.array([1176.,1360.])

def fit(t,h,w):
    # Return slope, residual-scaled SE and linear observation weights.
    c=t-np.average(t,weights=w)
    a=c*w/(w@c**2)
    b=a@h
    err=h-np.average(h,weights=w)-b*c
    return b,np.sqrt((w@err**2)/((len(h)-2)*(w@c**2))),a

def hot_data():
    out=[]
    for temperature in HOT_T:
        x,h,u=mixing(temperature)
        i=np.searchsorted(x,.5)
        s=slice(i-1,i+1)
        assert np.isfinite(u[s]).all()
        # Local interpolation and two alternatives, with no old thermodynamic curve.
        w=np.array([x[i]-.5,.5-x[i-1]])/(x[i]-x[i-1])
        near=np.argsort(abs(x-.5))[:3]
        out.append([temperature,*x[s],w@h[s],PchipInterpolator(x,h)(.5),
                    np.polyval(np.polyfit(x[near]-.5,h[near],2),0),
                    np.linalg.norm(w*u[s]),w@u[s]])
    write('matched_hot.csv','T xK_left xK_right H_linear H_pchip H_quadratic independent_scale coherent_scale',out)
    mat=np.array(out)
    b=np.diff(mat[:,3:6],axis=0)[0]/np.diff(HOT_T)[0]
    hse=np.linalg.norm(mat[:,6])/184
    print('Local interpolations and independent scale',mat,b,hse)
    return b[0],hse

def ratio_test(hot,sighot):
    rows=[]
    for name,w in [('inverse_SD2',SD**-2),('equal',np.ones(len(T))),('inverse_SE2',N/SD**2)]:
        slope,se,a=fit(T,H,w)
        # Weighted slope in the cooler interval is a convex combination
        # of pairwise secants. Extreme value with T^2 CpE nondecreasing.
        factor=-a@(1/T)
        bound=1/(np.prod(HOT_T)*factor)
        excess=slope-BASE
        diff=hot-bound*excess
        err=np.hypot(sighot,bound*se)
        rows.append([name,slope,se,excess,hot/excess,bound,diff,err,diff/err,BASE+hot/bound])
        assert np.isclose(a@T,1) and abs(a.sum())<1e-12
        if name=='inverse_SD2':
            assert abs(slope-77.06)<.04 and abs(se-5.75)<.01
    print('cooler slope, scale, excess, ratio, bound, contrast and scale',rows)
    write('matched_ratio.csv','weight Cp slope_SE excess ratio lower_bound contrast scale standardized max_total_if_equal',rows)
    return rows[0]

def remove_line(y,w):
    slope,_,_=fit(T,y,w)
    return y-np.average(y,weights=w)-slope*(T-np.average(T,weights=w))

def test_models(hot):
    ref=model_set()
    models={'original':ref['prior'],'constant':ref['constant'],
            'variance':Joint('variance',hot=4*hot),'equal_low':Joint('finiteL',3,hot=4*hot),
            'equal_high':Joint('finiteH',3,hot=4*hot),
            'unequal_matched':Joint('unequal',1,hot=4*hot)}
    # Unequal weights used a cooler correlation that includes these data.
    # The resulting model comparison is descriptive.
    w=SD**-2
    slope,se,a=fit(T,H,w)
    err=remove_line(H,w)
    summary=[]
    detail=[]
    bands=[]
    for label,m in models.items():
        pred=np.array([m.h(t)[1]/4 for t in T])+BASE*T
        pred+=np.average(H-pred,weights=w)
        curve=remove_line(pred,w)
        shape=curve-err
        rms,mx=p.metrics(pred-H)
        summary.append([label,a@pred,rms,mx,*p.metrics(shape),abs(curve).max()])
        for i,t in enumerate(T):
            detail.append([label,t,H[i],SD[i],int(N[i]),pred[i],err[i],curve[i]])
        def secant(l,r):
            return (m.h(r)[1]-m.h(l)[1])/(4*(r-l))
        cold,warm=secant(800.,850.),secant(1025.,1075.)
        bands.append([label,cold,warm,cold-warm])
    print('model checks',np.array([r[1:] for r in summary]).round(3))
    write('matched_models.csv','model effective_total_Cp rms_H worst_H rms_detrended worst_detrended peak_curvature',summary)
    write('matched_points.csv','model T H_obs SD n H_pred detrended_data detrended_model',detail)
    write('matched_design.csv','model Cex800_850 Cex1025_1075 difference',bands)
    sep=abs(bands[2][-1]-bands[-1][-1])
    print('bands',bands,'separation',sep,'maximum equal per-band 95% halfwidth for disjoint intervals',sep/(2*np.sqrt(2)))
    # Fit the inverse-square coefficient to cool data alone, without
    # sharing the two high-temperature data with the regression.
    A=(slope-BASE)/(-a@(1/T))
    print('inverse-square reversed hot mean',A/np.prod(HOT_T),se/(-a@(1/T)*np.prod(HOT_T)))
    # Pure-reference-independent shape check, after removal of intercept and linear term.
    z=remove_line(-1/T,w)
    var=(w@(z*z))
    beta=w@(z*err)/var
    resid=err-beta*z
    se_beta=np.sqrt((w@(resid**2))/((len(T)-3)*var))
    norm=np.prod(HOT_T)
    print('shape only implied hot Cp and residual-scaled 95% halfwidth',beta/norm,
          student.ppf(.975,len(T)-3)*se_beta/norm)
    for h in [T[0],T[-1]]:
        keep=T!=h
        print('omit',h,fit(T[keep],H[keep],w[keep])[0])
    return bands,summary,detail

def plot(bands,summary,detail):
    import matplotlib.pyplot as plt
    fig,(a,b)=plt.subplots(1,2,figsize=(10.4,3.95),gridspec_kw={'width_ratios':[1.12,1]})
    navy,teal,red,grey='#123650','#00725E','#BA4E21','#64748B'
    for ax in (a,b):
        ax.spines[['right','top']].set_visible(False)
        ax.tick_params(labelsize=9,colors=navy)
        ax.grid(axis='y',alpha=.22)
        ax.set_axisbelow(True)
    a.errorbar(T,remove_line(H,SD**-2)/1000,yerr=SD/np.sqrt(N)/1000,fmt='o',ms=4,
               capsize=2,color=grey,label='Drop means ± SD/√n')
    for idx,c,ls,title in [(2,teal,'-','Inverse square'),(5,red,'--','Unequal weights')]:
        line=np.array([r[-1] for r in detail if r[0]==bands[idx][0]])/1000
        a.plot(T,line,color=c,ls=ls,label=title,lw=2)
    a.set(xlabel='Temperature (K)',ylabel='Enthalpy after linear trend removal (kJ/mol)',ylim=(-5.1,4.9))
    a.set_title('A   Existing data barely resolve curvature',loc='left',color=navy,fontsize=11)
    a.legend(frameon=False,fontsize=8,loc='lower right')
    for j,(idx,name,col) in enumerate([(3,'Equal, low gap',navy),(2,'Inverse square',teal),(5,'Unequal weights',red)]):
        b.plot([0,1],bands[idx][1:3],marker='o',lw=2.2,color=col)
        b.text(.04,bands[idx][1]+[-1.25,.42,.25][j],name,color=col,fontsize=9)
    b.set(xticks=[0,1],xticklabels=['800–850','1025–1075'],xlim=(-.12,1.14),ylim=(3.5,14.5),
          xlabel='Proposed measurement interval (K)',ylabel='Mean excess heat capacity (J/mol/K)')
    b.set_title('B   A sharper test at fixed composition',loc='left',color=navy,fontsize=11)
    fig.tight_layout(w_pad=2.2)
    for ext in ['pdf','png']:
        fig.savefig(OUT/('matched_design.'+ext),dpi=150)
    plt.close(fig)

if __name__=='__main__':
    hot,se=hot_data()
    ratio_test(hot,se)
    plot(*test_models(hot))
