"""Comparative figure and supporting checks for the matched study."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from joint_test import p, E, write, OUT
from matched import fit, SD, H, T, BASE
from cooperative import Cooperative, Joint, band


def run():
    with open(OUT/'matched_hot.csv') as file:
        h=[float(r['H_linear']) for r in csv.DictReader(file)]
    hot=(h[1]-h[0])/184
    models={'Inverse square':Joint('variance',hot=4*hot),
            'Unequal weights':Joint('unequal',m=1,hot=hot*4),
            'Cooperative, m = 1':Cooperative(1,hot,30.63/4),
            'Cooperative, m = 2':Cooperative(2,hot,30.63/4)}
    rows=[]
    for name,m in models.items():
        w=SD**-2
        pred=BASE*T+np.array([m.h(t)[1]/4 for t in T])
        residual=pred-H
        residual-=np.average(residual,weights=w)
        z=pred-np.average(pred,weights=w)-fit(T,pred,w)[0]*(T-np.average(T,weights=w))
        ex=[]
        for k,l,r,cp in [(.25,1158,1344,69.05),(.5,884,1083,77.06),(.75,1157,1330,74.95)]:
            ex.append((1-k)*64.183+k*71.965+4*k*(1-k)*band(m,l,r)-cp)
        terr=np.array([(E@p.CP_PURE+p.PAIRS@m.cp(t))/(E@p.MASS) for t in np.arange(773.15,974,50)])-[1.63,1.64,1.65,1.64,1.66]
        rows.append([name,*p.metrics(residual),max(abs(z)),*ex,*p.metrics(terr)])
    write('matched_checks.csv','model H_rms H_worst detrended_peak Cp25_err Cp50_err Cp75_err ANL_Cp_rms ANL_Cp_worst',rows)
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.6,4.1),gridspec_kw={'width_ratios':[1.35,1]})
    for a in (ax,bx):
        a.grid(axis='y',lw=.6,alpha=.28)
        a.tick_params(labelsize=9)
        a.spines[['top','right']].set_visible(False)
    navy,grey='#133352','#5D7187'
    colors=['#008172','#B45024',navy,grey]
    tt=np.arange(788.,1361.)
    for n,((name,m),c) in enumerate(zip(models.items(),colors)):
        ax.plot(tt,[m.cp(t)[1]/4 for t in tt],label=name,color=c,lw=2,ls=['-','--','-',':'][n])
        val=band(m,800,850)-band(m,1025,1075)
        bx.bar(n,val,color=c,width=.59)
        bx.text(n,val+(.2 if val>0 else -.2),f'{val:+.2f}',ha='center',va='bottom' if val>0 else 'top',fontsize=10)
    ax.axvspan(800,850,color=grey,alpha=.12)
    ax.axvspan(1025,1075,color=grey,alpha=.12)
    ax.set(xlabel='Temperature (K)',ylabel='Excess heat capacity (J/mol/K)',ylim=(0,16),xlim=(780,1360))
    ax.set_title('A   Equimolar LiF–KF',loc='left',color=navy,fontsize=12)
    ax.legend(fontsize=8,frameon=False,loc='upper right')
    bx.set(xticks=range(4),xticklabels=['Inverse\nsquare','Unequal\nweights','Coop.\nm = 1','Coop.\nm = 2'],ylim=(-2.5,8),ylabel='Lower minus upper mean (J/mol/K)')
    bx.axhline(0,color=navy,lw=.8)
    bx.set_title('B   Two shaded temperature intervals',loc='left',color=navy,fontsize=12)
    fig.tight_layout()
    for ext in ['png','pdf']:
        fig.savefig(OUT/('discrimination.'+ext),dpi=150)
if __name__=='__main__':
    run()
