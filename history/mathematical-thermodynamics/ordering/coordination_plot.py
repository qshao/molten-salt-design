"""Create figures from the checked main cases and sensitivity runs."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from coordination import OUT, Cooperative, LIMIT, R, COLD, DS

def read(file):
    with (OUT/file).open() as f:
        return list(csv.DictReader(f))

def plot():
    scores={r['case']:r for r in read('coordination_scores.csv')}
    prof=read('coordination_profile.csv')
    teal,orange,blue,gray='#007864','#BA4B22','#123955','#657383'
    fig,(l,r)=plt.subplots(1,2,figsize=(10.6,4.0))
    for ax in (l,r):
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y',alpha=.19)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=9)
    l.axhspan(COLD-DS,COLD+DS,color=gray,alpha=.15,label='Pooled estimate ± one scale')
    m=np.linspace(.45,1.13,100)
    l.plot(m,1.5*R*m,lw=1.6,ls=':',color=gray,label='Theoretical ceiling')
    for k,c,lab in [('pooled',teal,'Fit to both intervals'),('closed',blue,'Zero background entropy')]:
        pts=[(float(y['m']),float(y['pooled_CpE'])) for y in prof if y['case']==k]
        l.plot(*zip(*pts),lw=2.3,color=c,label=lab)
    f=float(scores['pooled_mixed']['m'])
    for x in [f,1]:
        l.axvline(x,color=gray,ls='--',lw=.8)
    l.set(ylim=(2,10.5),xlim=(.45,2.02),xticks=[.5,f,1,1.5,2],xticklabels=['0.5','0.80','1','1.5','2'],xlabel='Effective modes per formula unit',ylabel='Mean excess heat capacity (J/mol/K)')
    l.set_title('A   Equimolar LiF–KF, 884–1083 K',loc='left',fontsize=11,color=blue)
    l.legend(loc='lower right',fontsize=8,frameon=False)
    t=np.linspace(775,1360,1400)
    for k,c,ls,lab in [('pooled_mixed',orange,'--','Least squares, m = 0.80'),('mild_mixed',teal,'-','Weaker coupling, m = 0.80'),('pooled_F',blue,'-','Pooled fit, m = 1'),('closed_two',gray,':','Zero background, m = 2')]:
        item=scores[k]
        o=Cooperative.__new__(Cooperative)
        o.m,o.field,o.J=[float(item[v]) for v in ['m','h_K','J_K']]
        o.na=8.34
        r.plot(t,[o.cp(v)[1]/4 for v in t],color=c,ls=ls,lw=2,label=lab)
    r.set(xlim=(775,1360),ylim=(-.4,14.3),xlabel='Temperature (K)',ylabel='Excess heat capacity (J/mol/K)')
    r.set_title('B   Sensitivity to the calibration rule',loc='left',fontsize=11,color=blue)
    r.legend(loc='upper center',ncol=2,frameon=False,fontsize=7.8,columnspacing=.9,handlelength=1.6)
    fig.tight_layout(w_pad=2.5)
    for ext in ['pdf','png']:
        fig.savefig(OUT/('coordination_comparison.'+ext),dpi=160)
    plt.close(fig)

if __name__=='__main__':
    plot()
