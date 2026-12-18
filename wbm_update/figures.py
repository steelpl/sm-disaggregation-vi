"""Render aggregate comparisons. No station, label or map input is needed."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent/'results'
INK='#163247'
MUTED='#516878'
GREEN='#087B70'
RUST='#AC4725'
BLUE='#375EA8'
GRID='#DFE6ED'
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':INK,
    'xtick.color':MUTED,'ytick.color':INK,'axes.labelcolor':INK,'savefig.dpi':150})


def style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=GRID,lw=.7)
    ax.axvline(0,color=INK,lw=1.)
    ax.tick_params(length=0,pad=6)
    ax.spines[:].set_visible(False)


def changes():
    a=pd.read_csv(OUT/'paired.csv').query("site=='all' and scope=='parent' and reference=='full'")
    q=a.set_index('method').loc[['mean','mean_all','mean_weak','nearby_b','nearby_k','nearby']]
    labels=['Native SMAP','SMAP and fills','Weaker prior','Offset only','Rate only','Offset and rate']
    fig,axes=plt.subplots(1,2,figsize=(10.8,4.05))
    fig.subplots_adjust(left=.155,right=.966,top=.67,bottom=.26,wspace=.68)
    fig.text(.023,.886,'How much did updating the coefficients improve the maps?',size=15,weight='bold')
    fig.text(.023,.785,'Reduction in spatial MSE relative to the fixed model (%)   /   Three 36 km parents   /   30-day updates',size=10.3,color=MUTED)
    for i,(ax,title) in enumerate(zip(axes,['Parent observations','Stations outside the test area'])):
        style(ax)
        a=q.iloc[i*3:i*3+3]
        ax.set_title(title,weight='bold',color=INK,loc='left',fontsize=11,pad=9)
        ax.set_yticks(range(3),labels[i*3:i*3+3])
        ax.set_xlim(*[(-.010,.068),(-15.0,6.9)][i])
        ax.set_xticks([[-.01,0,.01,.02,.03,.04,.05,.06],[-15,-10,-5,0,5]][i])
        ax.set_ylim(2.55,-.55)
        for j,(_,u) in enumerate(a.iterrows()):
            s,lo,hi=100*u.skill,100*u.lo,100*u.hi
            col=GREEN if s>0 else RUST
            ax.plot([lo,hi],[j,j],color=col,lw=2.4,solid_capstyle='round')
            ax.scatter(s,j,color=col,s=63,edgecolor='white',linewidth=.9,zorder=4)
            value=f'{s:+.3f}' if i==0 else f'{s:+.2f}'
            ax.annotate(value,(hi,j),xytext=(5,0),textcoords='offset points',va='center',
                         color=col,weight='bold',size=9.2,bbox=dict(facecolor='white',edgecolor='none',pad=.7))
    fig.text(.024,.093,'The axes have different scales. Lines span 95% of paired 30-day block resamples.',size=9.6,color=MUTED)
    fig.text(.024,.034,'The parent updates both coefficients. The station updates exclude every pixel in the target 9 km area.',size=9.6,color=MUTED)
    fig.savefig(OUT/'updates.png')
    plt.close(fig)


def replication():
    a=pd.read_csv(OUT/'additional.csv')
    d=a.query("period=='all' and scope=='parent' and reference=='coarse'")
    regions=['Texas_2022','Spain_2023','Spain_2024','original']
    names=['Texas 2022','Spain 2023','Spain 2024','Original sample']
    f,ax=plt.subplots(figsize=(9.55,5.1))
    f.subplots_adjust(left=.183,right=.86,top=.735,bottom=.212)
    f.text(.024,.906,'Do repeated offset updates help?',weight='bold',size=15.8)
    f.text(.024,.832,'Spatial MSE reduction relative to a uniform parent (%)   /   Fixed 9 km background and rainfall response',size=10.2,color=MUTED)
    style(ax)
    ax.axhspan(2.5,3.5,color='#F0F4F7',zorder=-10)
    ax.set_xlim(-2,5.25)
    ax.set_ylim(3.55,-.55)
    ax.set_yticks(range(len(regions)),names)
    ax.get_yticklabels()[-1].set_weight('bold')
    ax.set_xticks(np.arange(-2,6))
    for k,lab,col,offset,marker in [('base','No update',MUTED,-.24,'o'),('once','Once after 30 days',BLUE,0,'s'),
                                    ('rolling','Every 30 days',GREEN,.24,'D')]:
        q=d[d.method==k].set_index('sample').loc[regions]
        y=np.arange(len(regions))+offset
        ax.hlines(y,q.lo*100,q.hi*100,color=col,lw=1.9)
        ax.scatter(q.skill*100,y,label=lab,c=col,marker=marker,zorder=3,s=40,linewidths=.65,edgecolor='white')
        for j,s in enumerate(q.skill):
            ax.text(5.62,j+offset,f'{100*s:+.2f}%',ha='left',va='center',weight='bold',color=col,size=9.1)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,.995),ncol=3,frameon=False,fontsize=9.5,borderaxespad=0)
    f.text(.024,.084,'Original sample includes Texas 2022 and both Spanish parents in 2024. Spain 2023 checks a different year at the same sites.',size=9.1,color=MUTED)
    f.text(.024,.034,'Updates require earlier measurements outside the target 9 km area. Lines span 95% of paired block draws.',size=9.1,color=MUTED)
    f.savefig(OUT/'replication.png')
    plt.close(f)


if __name__=='__main__':
    changes()
    replication()
