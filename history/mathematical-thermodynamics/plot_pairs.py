"""Figures for the binary thermal reference note."""
from thermal_pairs import *
import matplotlib.pyplot as plt

navy,blue,teal,orange,grey='#193657','#416EA8','#007667','#B55120','#687589'
def style(axes):
    for ax in axes:
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',color='#d8e0e9',linewidth=.6)
        ax.set_axisbelow(True)
        ax.tick_params(colors=navy,labelsize=9)

def plot():
    fig,axes=plt.subplots(1,2,figsize=(10,3.65))
    style(axes)
    ax,bx=axes
    prior=Thermal(cap=np.zeros(2),offset=0)
    thermal=Thermal()
    labels=[r[0] for r in f.ROWS[2:]]
    idx=np.arange(len(labels))
    ref=np.array([r[-1] for r in f.ROWS[2:]])
    ax.axhline(0,color=navy,lw=.7)
    for model,shift,clr,label in [(prior,-.17,grey,'Original'),(thermal,.17,teal,'Binary heat capacities')]:
        ax.bar(idx+shift,scores(model)[0]-ref,.32,color=clr,label=label)
    ax.set(xticks=idx,xticklabels=labels,ylabel='Model minus MSTDB-TC (K)',xlabel='Round-robin composition ID',ylim=(-5,9))
    ax.legend(frameon=False,fontsize=8,loc='upper left')
    ax.set_title('A   Liquidus at fixed composition',loc='left',fontsize=11,color=navy)
    T=np.linspace(740,1100,120)
    for model,col,label,ls in [(prior,grey,'Original',':'),(thermal,teal,'Binary heat capacities','-'),
                               (Thermal('modes'),blue,'Two states, LL','--'),
                               (Thermal('modes',branch=(1,1)),orange,'Two states, HH','-.')]:
        cp=[(E@CP_PURE+PAIRS@model.cp(t))/(E@MASS) for t in T]
        bx.plot(T,cp,ls,color=col,lw=1.8,label=label)
    bx.plot(T,(69.822+.000679*T+2137152/T**2)/(E@MASS),color=navy,lw=1.6,label='2024 assessment')
    bx.errorbar(273.15+np.arange(500,701,50),[1.63,1.64,1.65,1.64,1.66],
                yerr=[.008,.008,.008,.005,.005],fmt='o',ms=3,color=navy,capsize=2,label='Argonne 2020 batch')
    bx.set(xlabel='Temperature (K)',ylabel='Liquid heat capacity (J/g/K)',ylim=(1.6,2.02))
    bx.set_title('B   Separate test at the eutectic composition',loc='left',fontsize=11,color=navy)
    bx.legend(frameon=False,ncol=2,fontsize=7.5,loc='upper center',columnspacing=1)
    fig.tight_layout()
    for ext in ['png','pdf']:
        fig.savefig(f.OUT/('thermal_comparison.'+ext),dpi=160)
    plt.close(fig)
if __name__=='__main__':
    plot()
