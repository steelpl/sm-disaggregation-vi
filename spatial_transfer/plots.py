"""Figures created solely from the archived numerical results."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np
import pandas as pd
from scipy.io import loadmat
from sites import OUT

INK='#16344A'
MUTED='#465E71'
TEAL='#00796D'
GOLD='#B9562C'
GRID='#DDE5E9'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,
   'xtick.color':MUTED,'ytick.color':INK,'axes.labelcolor':MUTED,'axes.titlecolor':INK,
   'axes.spines.left':False,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False})


def bars(ax,labels,frame,head,sub):
    y=np.arange(len(labels))
    ax.axvline(0,color=INK,lw=.85,zorder=2)
    ax.grid(axis='x',color=GRID,lw=.7,zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlim(-10,21.5)
    ax.set_xticks([-10,-5,0,5,10,15,20],['−10','−5','0','5','10','15','20'])
    ax.set_yticks(y,labels=list(labels.values()))
    ax.set_ylim(len(y)-.45,-.6)
    ax.tick_params(length=0,pad=6)
    ax.text(0,1.21,head,weight='bold',transform=ax.transAxes,fontsize=12)
    ax.text(0,1.065,sub,transform=ax.transAxes,color=MUTED,fontsize=9)
    for j,k in enumerate(labels):
        v=100*frame.loc[k,'skill']
        c=GOLD if v<0 else TEAL
        ax.barh(j,v,color=c,height=.55)
        x=v+.45 if v>=0 else v-.45
        ax.text(x,j,f'{v:+.2f}%',ha='left' if v>=0 else 'right',va='center',
                color=c,fontsize=9,weight='bold',clip_on=False,
                bbox=dict(facecolor='white',pad=.25,edgecolor='none'))


def summary():
    large=pd.read_csv(OUT/'regional_scores.csv',keep_default_na=False)
    hls=pd.read_csv(OUT/'hls_scores.csv',keep_default_na=False)
    fine=pd.read_csv(OUT/'ismn_summary.csv')
    fig,axes=plt.subplots(3,1,figsize=(9.7,9.1),gridspec_kw={'height_ratios':[4,4,4]})
    fig.subplots_adjust(top=.824,bottom=.116,left=.3,right=.95,hspace=.75)
    fig.text(.046,.95,'Spatial recovery weakens at the station scale',weight='bold',fontsize=17)
    fig.text(.046,.906,'Change in spatial MSE relative to uniform allocation. Positive values indicate lower error.',
             color=MUTED,fontsize=10.5)
    bars(axes[0],{'static':'Land properties','rain':'Antecedent rain','static_rain':'Land + rain',
         'lag30':'Rain shifted by 30 days'},
         large[(large.scope=='REGION_MEAN')&(large.subset=='both')].set_index('method'),
         'a    108 to 36 km   |   Broad sample','2,949 blocks, six regions weighted equally, 2023 and 2024')
    bars(axes[1],{'single':'NDVI alone','static_rain':'Land + rain','combined':'Land + rain + NDVI',
         'residual_added':'NDVI fitted to residuals'},
         hls[(hls.site=='MEAN')&(hls.period=='both')].set_index('method'),
         'b    108 to 36 km   |   HLS test','Five additional blocks, 1,597 fully observed block-days, 2023 and 2024')
    bars(axes[2],{'single':'NDVI alone','soil_elev':'Soil + elevation','fixed_rain':'Soil + elevation + rain',
         'combined':'All three + NDVI'},
         fine[fine.subset=='all'].set_index('method'),
         'c    36 to 1 km   |   Independent ISMN test','53 stations in three parent cells, Texas in 2022 and Spain in 2024')
    fig.text(.045,.043,'The three tests use different samples. At 1 km, soil and elevation retain 9 km support and rain retains 0.1° support.',
             fontsize=9.2,color=MUTED)
    fig.savefig(OUT/'transfer.png',dpi=155,facecolor='white')
    plt.close(fig)


def coverage(base):
    df=pd.read_csv(base/'metrics_by_block.csv.gz',keep_default_na=False)
    a=df[(df.subset=='both')&(df.method=='static_rain')].copy()
    a['value']=100*(1-a.mse/a.target)
    mask=loadmat(base/'cover.mat')['lc']
    assert mask[1800,600]==0
    bg=(mask!=0).reshape(720,5,1440,5).mean((1,3))
    fig,ax=plt.subplots(figsize=(12,5.5))
    fig.subplots_adjust(left=.055,right=.975,top=.78,bottom=.21)
    ax.imshow(bg,extent=[-180,180,-90,90],origin='upper',vmin=0,vmax=1,interpolation='nearest',
              cmap=LinearSegmentedColormap.from_list('base',['#F9FBFC','#E0E5E6']),aspect='auto')
    colors=LinearSegmentedColormap.from_list('change',['#A53815','#F39F6B','#FCF7DD','#49ACA2','#005F59'])
    p=ax.scatter(a.lon,a.lat,c=a.value,s=9,linewidths=0,cmap=colors,norm=TwoSlopeNorm(vmin=-25,vcenter=0,vmax=25),zorder=3)
    ax.set_xlim(-180,180)
    ax.set_ylim(-58,61)
    ax.set_xticks(range(-150,151,30),[f'{abs(x)}°'+('W' if x<0 else 'E' if x>0 else '') for x in range(-150,151,30)])
    ax.set_yticks([-45,-15,15,45],['45°S','15°S','15°N','45°N'])
    ax.tick_params(length=0,pad=5,labelsize=9)
    ax.grid(color='#C5D0D7',lw=.45,alpha=.65)
    cb=fig.colorbar(p,cax=fig.add_axes([.31,.095,.38,.023]),orientation='horizontal',extend='both')
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0,labelsize=8)
    cb.set_label('Spatial MSE reduction relative to uniform allocation (%)',fontsize=9)
    fig.text(.052,.907,'Where land properties and antecedent rain improved recovery',weight='bold',fontsize=16)
    fig.text(.052,.844,f'{(a.value>0).sum():,} of {len(a):,} blocks improved. Dots mark tested locations only. Grey land was outside the sample or lacked sufficient observations.',
             color=MUTED,fontsize=10)
    fig.savefig(OUT/'coverage.png',dpi=155,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    summary()
    coverage(Path(sys.argv[1]))
