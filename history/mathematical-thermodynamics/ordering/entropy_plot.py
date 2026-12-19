"""Plot the calibrated cases and the independent activity diagnostic."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from activity_audit import models, logs, OUT, R, write, p

def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))

def run():
    curves=read('vibration_profiles.csv')
    acts=read('activity_bands.csv')
    fig,(a,b)=plt.subplots(1,2,figsize=(10.6,4.1),gridspec_kw={'width_ratios':[1.1,1]})
    navy,teal,red,gray='#143452','#007564','#b5471f','#657389'
    for ax in [a,b]:
        ax.grid(axis='y',alpha=.19)
        ax.set_axisbelow(True)
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=9)
    for var,col,lab in [('Sord',navy,'Local ordering'),('Svib',teal,'Vibrations'),('Sex',red,'Total excess')]:
        vals=[]
        for key in ['V46','V51']:
            pts=[r for r in curves if r['case'].startswith(key) and r['case'].endswith('m1_n2')]
            t=[float(r['T']) for r in pts]
            vals.append([float(r[var]) for r in pts])
        a.fill_between(t,*vals,color=col,alpha=.24)
        for j,y in enumerate(vals):
            a.plot(t,y,color=col,lw=1.8,ls=['-','--'][j],label=lab if j==0 else None)
    a.set(xlabel='Temperature (K)',ylabel='Molar entropy contribution (J/mol/K)',ylim=(-5.1,.35),xlim=(775,1360))
    a.set_title('A   Equimolar LiF–KF, one ordering mode',loc='left',color=navy,fontsize=11)
    a.legend(frameon=False,fontsize=8,loc='lower right')
    for j,(key,col,label) in enumerate([('reported',red,'Published range'),('liquid',teal,'Liquid reference'),('solid',navy,'Solid reference')]):
        for i,name in enumerate(['LiF','NaF','KF']):
            v=[r for r in acts if r['species']==name and (key=='reported' or r['standard']==key)]
            field='reported' if key=='reported' else 'model'
            lo=min(float(r[field+'_min']) for r in v)
            hi=max(float(r[field+'_max']) for r in v)
            x=i+(j-1)*.21
            b.plot([x,x],[lo,hi],lw=7,color=col,solid_capstyle='butt',label=label if i==0 else None)
            b.plot([x,x],[lo,hi],ls='',marker='_',ms=9,color=col)
    b.set_title('B   FLiNaK activities, 959–1007 K',loc='left',color=navy,fontsize=11)
    b.set(xticks=[0,1,2],xticklabels=['LiF','NaF','KF'],xlim=(-.52,2.52),ylim=(0,.92),ylabel='Activity',xlabel='Salt component')
    b.legend(frameon=False,fontsize=8,loc='upper right')
    fig.tight_layout(w_pad=2)
    for ext in ['pdf','png']:
        fig.savefig(OUT/('entropy_comparison.'+ext),dpi=150)
    plt.close(fig)

def pressure():
    rows=[]
    cases=models()
    for t in [959,970]:
        ratio=np.exp((33415-23628)/t+19.9-31.4)
        liq=ratio*np.exp(-p.f.fusion(t)[0]/(R*t))
        for key,o in cases.items():
            v=-R*t*t*(logs(o,t+.01)[0,0]-logs(o,t-.01)[0,0])/.02
            rows.append([key,t,ratio,liq,R*(33415-23628),R*np.hypot(547,445),v])
    write('pressure_check.csv','case T raw_ratio liquid_ratio apparent_H slope_scale model_H',rows)

if __name__=='__main__':
    run()
    pressure()
