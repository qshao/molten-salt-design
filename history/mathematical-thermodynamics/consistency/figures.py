"""Figures for the report. See README.md for provenance."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from matplotlib.lines import Line2D
import numpy as np
from vapors import read,save,HERE,OUT,E
from window_design import levels,array

ink='#173450'
green='#007669'
orange='#BA4B26'
blue='#3e70a3'
gold='#bb8421'
gray='#52667b'
plt.rcParams.update({'font.size':9.2,'font.family':'DejaVu Sans','axes.spines.right':False,
                     'axes.spines.top':False,'axes.edgecolor':'#b7c4cf','axes.labelcolor':ink,
                     'text.color':ink,'xtick.color':gray,'ytick.color':gray,
                     'axes.titleweight':'bold','axes.titlepad':10,'axes.titlesize':10.7,
                     'legend.frameon':False,'axes.axisbelow':True,'lines.linewidth':1.8,
                     'pdf.fonttype':42,'axes.grid':False})
def rows(key):
    return read(OUT/(key+'.csv'))
def publish(fig,name):
    for ft in ['pdf','png']:fig.savefig(HERE/(name+'.'+ft),dpi=170,bbox_inches='tight',pad_inches=.06)
    plt.close(fig)

def mechanism():
    data=rows('joint_21')
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.25),layout='constrained',width_ratios=[1.04,1])
    a.set_title('A    Equimolar LiF–KF',loc='left')
    t=np.arange(775,1361,2)
    for x in [800,1000,1250]:
        a.axvspan(x,x+50,color='#e1e9f1',alpha=.85,lw=0)
    for tag,col,label in [('inverse',ink,'Inverse square'),('V46_1_2',green,'V46'),('V51_1_2',orange,'V51')]:
        r=[k for k in data if k['name']==tag and k['state']=='ok']
        h=levels(r,t)
        C=np.diff(h,axis=1)/2
        center=next(i for i,k in enumerate(r) if k['i']==k['j']=='10')
        a.plot(t[:-1]+1,C[center],color=col,label=label)
        a.fill_between(t[:-1]+1,C.min(axis=0),C.max(axis=0),color=col,alpha=.12,lw=0)
    a.set(xlim=(775,1360),ylim=(0,15),xlabel='Temperature (K)',ylabel='Excess heat capacity (J mol$^{-1}$ K$^{-1}$)')
    a.legend(ncol=3,loc='upper center',fontsize=8.1,handlelength=1.6,columnspacing=.95)
    b.set_title('B    Three-window contrast',loc='left')
    b.set_xlabel('$D_0$  (J mol$^{-1}$ K$^{-1}$)')
    b.axvline(0,color=ink,lw=.8)
    b.grid(axis='x',color='#dde6ee')
    keys=['inverse','independent0.5','independent1','independent2','closed1','closed2','V46_1_2','V51_1_2']
    names=['Inverse square','Independent ½','Independent 1','Independent 2','Ordering 1','Ordering 2','V46','V51']
    for k,(key,y) in enumerate(zip(keys,range(7,-1,-1))):
        r=next(x for x in rows('comparison') if x['name']==key)
        c=[ink,blue,blue,blue,gray,gray,green,orange][k]
        b.plot([float(r['D0_low']),float(r['D0_high'])],[y,y],lw=3.2,color=c,solid_capstyle='round')
        b.scatter(float(r['D0']),y,s=44,color=c,edgecolors='white',linewidths=.85,zorder=4)
    b.set_yticks(np.arange(7,-1,-1),names,fontsize=8.4)
    b.set_xlim(-1.6,5.05)
    b.set_ylim(-.6,8.6)
    b.axvline(1.990332,color=gold,lw=1.3,linestyle='--')
    b.text(2.09,7.87,r'Limit for $q\leq70$',color='#926314',fontsize=8.5)
    publish(fig,'mechanism')

def diagnostic():
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.10),layout='constrained',width_ratios=[1,1.04])
    def get(key,**terms):
        return [r for r in rows(key) if all(r[k]==v for k,v in terms.items())]
    a.set_title('A    Required range expansion',loc='left')
    t=np.arange(959.,1008.)
    for c,label,k in [(ink,'Assessment','assessment'),(blue,'Argonne DSC','DSC'),(green,'Argonne MDSC','MDSC')]:
        d=get('method_stress',Cp_method=k,pure='1987',fusion_source='assessment')
        a.plot(t,array(d,'min_factor'),color=c,label=label,ls="--" if k=="DSC" else "-",lw=1.3 if k=="DSC" else 2.2)
    data=get('method_stress')
    z=array(data,'min_factor').reshape(49,-1)
    a.fill_between(t,z.min(axis=1),z.max(axis=1),color=blue,alpha=.13,lw=0)
    a.axhline(1,color=orange,lw=1,linestyle='--')
    a.text(960,1.025,'No expansion',fontsize=8,color=orange)
    a.set(xlim=(959,1007),ylim=(.96,2.25),xlabel='Temperature (K)',ylabel='Smallest multiplier on activity bounds')
    a.set_xticks([960,970,980,990,1000])
    a.legend(loc='upper center',ncol=2,fontsize=7.7,columnspacing=1.0,handlelength=1.3)
    b.set_title('B    Lowest possible signal ratio',loc='left')
    num=np.arange(5)
    for x,label,c,m,offs in [('none','Pure dimers',blue,'o',-.21),('statistical','Statistical',green,'s',0),('MP2','Molecular',orange,'D',.21)]:
        d=get('envelope',level=x,heat='central')
        b.plot(num+offs,array(d,'min_lower'),marker=m,color=c,ms=6,ls='none',label=label)
    b.axhline(1,color=ink,ls='--',lw=1)
    b.axvline(2.5,color='#ced8e3',lw=1)
    b.set(yscale='log',ylim=(.19,17),ylabel='Minimum predicted / observed',xlim=(-.5,4.5))
    b.set_xticks(num,['993','1076','1195','1000','1100'])
    b.set_yticks([.25,.5,1,2,4,8],['0.25','0.5','1','2','4','8'])
    b.text(.29,-.20,'Effusion (K)',transform=b.transAxes,ha='center')
    b.text(.805,-.20,'Transport (K)',transform=b.transAxes,ha='center')
    b.legend(fontsize=7.8,handletextpad=.2,borderaxespad=.35,loc='upper left')
    publish(fig,'diagnostic')

if __name__=='__main__':
    mechanism()
    diagnostic()
