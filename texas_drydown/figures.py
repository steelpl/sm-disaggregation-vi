"""Aggregate figures only. No station identifiers, coordinates or series."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from rain import OUT

NAVY='#15374b'
TEAL='#007b72'
GREY='#597080'
RED='#b14a2f'
LIGHT='#e4eaf0'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':NAVY,
                     'axes.labelcolor':GREY,'xtick.color':GREY,'ytick.color':NAVY,
                     'axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'axes.spines.bottom':False})


def spatial():
    f=plt.figure(figsize=(12,5.8))
    f.text(.03,.905,'Do the same pixels dry faster in different years?',fontsize=18,weight='bold')
    f.text(.03,.84,'Texas TxSON    |    24 storm windows in 2021 and 2022    |    Bars show 95% intervals from resampling storms',fontsize=11,color=GREY)
    a=pd.read_csv(OUT/'repeatability.csv').query("case=='primary' and unit=='pixel'")
    b=pd.read_csv(OUT/'transfer.csv').query("method=='combined' and reference=='zero'")
    targets=['theta0','k','loss4']
    for left,df,key,title,sub,lim,ticks in [
        (.225,a,'r','A    Repeatability','Correlation between years',(-.13,1.01),[0,.25,.5,.75,1]),
        (.628,b,'skill','B    Prediction at new sites','MSE reduction vs zero contrast',(-.42,.235),[-.4,-.2,0,.2])]:
        ax=f.add_axes([left,.265,.275,.427])
        f.text(left,.749,title,fontsize=12,weight='bold')
        ax.set_xlim(lim)
        ax.set_ylim(2.5,-.5)
        ax.set_xticks(ticks)
        ax.set_xlabel(sub,labelpad=8)
        if key=='skill':
            ax.xaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
        ax.set_yticks([])
        ax.tick_params(length=0,pad=7)
        ax.axhspan(.51,1.49,color='#f2f6f8',zorder=-3)
        ax.grid(axis='x',color=LIGHT)
        ax.axvline(0,color='#899eaa',lw=1.4)
        for i,tar in enumerate(targets):
            if key=='r':
                label=['Initial moisture  '+r'$\theta_0$','Recession rate  '+r'$k$','Four-day decline'][i]
                ax.text(-.08,i,label,va='center',ha='right',transform=ax.get_yaxis_transform(),fontsize=11)
            for scope,off,col in [('parent',-.15,NAVY),('local',.15,TEAL)]:
                row=df[(df.target==tar)&(df.scope==scope)].iloc[0]
                v=row[key]
                label=f'{v:.2f}' if key=='r' else f'{v:+.1%}'
                ax.plot([row.lo,row.hi],[i+off]*2,lw=2,color=col,solid_capstyle='round')
                ax.scatter(v,i+off,color=col,s=64,zorder=5,edgecolor='white')
                ax.text(1.045,i+off,label,transform=ax.get_yaxis_transform(),color=col,va='center',weight='bold')
    f.text(.032,.102,'●   Across the 36 km cell',color=NAVY,weight='bold')
    f.text(.27,.102,'●   Within 9 km areas',color=TEAL,weight='bold')
    f.text(.032,.04,'Panel B excludes the entire test area from the 2021 fit. Predictions use soil, topography, HLS NDVI and MRMS rainfall.',fontsize=10,color=GREY)
    f.savefig(OUT/'spatial.png',dpi=145)
    plt.close(f)


def parent(base):
    d=pd.read_csv(base/'parent_days_private.csv')
    x=d[d.lag<=4].groupby('lag').agg(events=('event','size'),observed=('ground_loss','mean'),merged=('merged_loss','mean'))
    assert (x.events==24).all()
    steps=pd.read_csv(base/'clock_steps_private.csv.gz').query("clock=='matched' and method=='WBM' and lag<=4")
    x['WBM']=(-steps.groupby('lag').value.mean().cumsum()).reindex(x.index,fill_value=0)
    x.to_csv(OUT/'profiles.csv',float_format='%.10g')
    g=pd.read_csv(OUT/'clock_switch.csv').query("clock=='matched' and sample=='all'").set_index('method')
    f=plt.figure(figsize=(11.7,5.7))
    f.text(.032,.915,'How well does the 36 km series preserve drying?',fontsize=18,weight='bold')
    f.text(.032,.843,'Texas TxSON    |    Morning SMAP retrievals with PGMN gap fills    |    Volumetric soil moisture in m³/m³',color=GREY,fontsize=11)
    f.text(.033,.742,'A    Mean loss since the storm',fontsize=12,weight='bold')
    f.text(.542,.742,'B    Error in daily change',fontsize=12,weight='bold')
    ax=f.add_axes([.09,.307,.364,.367])
    for key,col,name in [('observed',NAVY,'TxSON'),('merged',RED,'SMAP + PGMN'),('WBM',TEAL,'WBM')]:
        ax.plot(x.index,x[key],c=col,label=name,lw=2.4,marker='o',ms=6)
    ax.grid(axis='y',color=LIGHT)
    ax.tick_params(length=0,pad=7)
    ax.set_ylim(-.002,.073)
    ax.set_yticks([0,.02,.04,.06])
    ax.set_xticks(range(5))
    ax.set_xlabel('Days since first post-rain observation',labelpad=8)
    ax.legend(frameon=False,ncol=3,bbox_to_anchor=(.5,-.33),loc='center',fontsize=9.6,handlelength=1.6,columnspacing=1.4)
    b=f.add_axes([.61,.307,.335,.367])
    for j,(idx,col) in enumerate([('merged',RED),('WBM',TEAL)]):
        vals=g.loc[idx,['same','switch']].to_numpy(float)
        pos=np.arange(2)+(j-.5)*.32
        b.bar(pos,vals,width=.30,color=col,zorder=2)
        for xx,val in zip(pos,vals):
            b.text(xx,val+.001,f'{val:.4f}',ha='center',weight='bold',color=col,fontsize=9.5)
    b.set_ylim(0,.036)
    b.set_yticks([0,.01,.02,.03])
    b.grid(axis='y',color=LIGHT)
    b.set_xticks([0,1],['Same source','Source changed'])
    b.tick_params(length=0,pad=7)
    b.set_xlabel('SMAP / PGMN flag on successive days',labelpad=8)
    f.text(.55,.172,'■   SMAP + PGMN',color=RED,weight='bold')
    f.text(.756,.172,'■   WBM',color=TEAL,weight='bold')
    f.text(.032,.084,'A uses all 24 storms. B compares mean absolute errors within 21 storms containing both types of day pairs.',color=GREY)
    f.text(.032,.038,'The continuous water balance model (WBM) uses the same dates. The flag identifies the source of the merged series.',color=GREY)
    f.savefig(OUT/'parent.png',dpi=145)
    plt.close(f)


if __name__=='__main__':
    spatial()
    parent(Path(sys.argv[1]))
