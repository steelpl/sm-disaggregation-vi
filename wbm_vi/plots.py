"""Draw validation intervals and a model-only illustration from remote results."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from inputs import OUT

INK='#17324A'
GRAY='#526878'
GREEN='#087C72'
RUST='#B95030'
BLUE='#325990'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':INK,
                     'xtick.color':GRAY,'ytick.color':INK,'font.size':10,'savefig.dpi':155})


def skill():
    d=pd.read_csv(OUT/'skill.csv').query("method=='joint'")
    sites=['Texas','Spain_N','Spain_S','three_parents']
    names=['Texas','Spain, north','Spain, south','Three parents']
    fig,axs=plt.subplots(1,2,figsize=(10.3,4.25))
    fig.subplots_adjust(left=.164,right=.986,top=.70,bottom=.24,wspace=.13)
    fig.text(.02,.892,'Does the WBM and vegetation model recover local differences?',weight='bold',size=15)
    fig.text(.02,.811,'Reduction in spatial MSE relative to a uniform 36 km parent (%)',color=GRAY,size=11)
    for j,(ax,key,title) in enumerate(zip(axs,['parent','local'],['Across each 36 km parent','Within 9 km areas'])):
        x=d[d.scope==key].set_index('site').loc[sites]
        ax.set_title(title,loc='left',size=11.5,weight='bold',pad=9)
        ax.set_ylim(3.55,-.55)
        ax.set_xlim(*[(-8.5,6.6),(-17.8,6.8)][j])
        ax.set_xticks([[-8,-6,-4,-2,0,2,4,6],[-16,-12,-8,-4,0,4]][j])
        ax.set_yticks(range(4),names if j==0 else ['']*4)
        if j==0:ax.get_yticklabels()[-1].set_weight('bold')
        ax.axhspan(2.5,3.5,color='#ECF3F7',zorder=0)
        ax.axvline(0,color=INK,lw=1.05,zorder=1)
        ax.grid(axis='x',color='#D6E1E6',lw=.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=6)
        ax.spines[:].set_visible(False)
        for i,(_,q) in enumerate(x.iterrows()):
            val,lo,hi=100*q.skill,100*q.lo,100*q.hi
            col=GREEN if val>0 else RUST
            ax.plot([lo,hi],[i]*2,color=col,lw=2.25,solid_capstyle='round')
            ax.scatter(val,i,color=col,s=53,edgecolor='white',linewidth=.9,zorder=4)
            ax.annotate(f'{val:+.2f}',(hi,i),xytext=(6,0),textcoords='offset points',
                        va='center',size=9.25,weight='bold',color=col,
                        bbox=dict(facecolor='#ECF3F7' if i==3 else 'white',edgecolor='none',pad=1.1))
    fig.text(.02,.085,'Points show held-out estimates. Lines span 95% of paired 30-day block resamples.',color=GRAY,size=9.6)
    fig.text(.02,.028,'Texas uses excluded 9 km areas. Both Spanish parents use Texas coefficients. Only one southern area has two sampled pixels.',size=8.7,color=GRAY)
    fig.savefig(OUT/'validation.png')
    plt.close(fig)


def example(base):
    v=np.load(base/'Texas_maps.npz')
    d=np.load(base/'Texas_drivers.npz')
    m=v['parent']
    k=v['k']
    slope=k.mean(1)
    # A representative drying day, chosen without looking at observations.
    ix=np.flatnonzero(slope>0)
    j=ix[np.argmin(abs(slope[ix]-np.median(slope[ix])))]
    day=pd.Timestamp(str(v['date'][j])).date().isoformat()
    date=np.flatnonzero(d['date']==v['date'][j]).item()
    w=d['w'][date]
    maps=[(d['x'][date,:,0]+d['x'][date,:,1])*.1,k[j],v['local_bias'][j],v['joint'][j]-m[j]]
    titles=['Smoothed NDVI anomaly','Local decay rate','Local offset','Final moisture anomaly']
    units=['NDVI','day⁻¹','m³/m³','m³/m³']
    fig,ax=plt.subplots(1,4,figsize=(11.8,4.35))
    fig.subplots_adjust(left=.022,right=.98,top=.75,bottom=.228,wspace=.16)
    fig.text(.022,.9,'How vegetation changes the daily moisture field',size=15,weight='bold')
    fig.text(.022,.824,f'Texas   /   {day}   /   WBM {w:.4f} m³/m³   /   Merged parent {m[j]:.4f} m³/m³   /   Map mean {v["joint"][j].mean():.4f} m³/m³',size=10.5,color=GRAY)
    for i,(a,val,title,u) in enumerate(zip(ax,maps,titles,units)):
        if i==1:lo,hi=val.min(),val.max()
        else:hi=np.max(abs(val));lo=-hi
        pic=a.imshow(val.reshape(36,36),cmap='viridis' if i==1 else 'BrBG',
                     interpolation='nearest',vmin=lo,vmax=hi)
        a.set_title(title,fontsize=10.3,pad=7,weight='bold')
        a.set_axis_off()
        bar=fig.colorbar(pic,ax=a,orientation='horizontal',shrink=.85,pad=.045,
                         fraction=.06,aspect=24,ticks=[lo,(lo+hi)/2,hi])
        bar.ax.xaxis.set_major_formatter(FormatStrFormatter('%.4f' if hi<.1 else '%.2f'))
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=0,labelsize=8)
        bar.ax.set_xlabel(u,fontsize=8.8,labelpad=1)
    fig.text(.022,.046,'Model illustration using the full 2021 fit. Each square shows 36 × 36 cells at nominal 1 km. The validation excludes each target area during fitting.',size=9,color=GRAY)
    fig.savefig(OUT/'fields.png')
    plt.close(fig)


if __name__=='__main__':
    skill()
    example(Path(sys.argv[1]))
