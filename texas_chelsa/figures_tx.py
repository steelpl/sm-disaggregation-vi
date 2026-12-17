"""Aggregate skill intervals and a storm illustration. No station data are drawn."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from tx_inputs import OUT, EVAL, RAIN_DATES, load_rain
from metrics_tx import parts

navy='#112f46'
slate='#4c6578'
teal='#007269'
red='#b54225'
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':slate,
                     'xtick.color':slate,'ytick.color':navy,'axes.titlecolor':navy,
                     'axes.spines.top':False,'axes.spines.right':False})


def panel(ax,series,keys,labels,lim,ticks):
    ax.set_xlim(lim)
    ax.set_ylim(len(keys)-.45,-.55)
    ax.set_xticks(ticks)
    ax.set_yticks(range(len(keys)),labels or ['']*len(keys))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=7)
    ax.grid(axis='x',color='#dfe7ee',lw=.8)
    ax.axvline(0,color='#7e91a0',lw=1.2)
    for i,key in enumerate(keys):
        if i%2==0:ax.axhspan(i-.48,i+.48,color='#f0f5f9',zorder=-2)
        val,lo,hi=100*series.loc[key,['skill','lo','hi']].to_numpy(float)
        if abs(val)<1.e-8:val=0
        colour=teal if lo>0 and val else (red if hi<0 and val else slate)
        ax.plot([lo,hi],[i,i],lw=2.1,c=colour,solid_capstyle='round')
        ax.scatter(val,i,facecolor=colour,edgecolor='white',s=65,linewidth=.85,zorder=3)
        label=f'{val:+.2f}%' if val else '0.00%'
        ax.text(1.04,i,label,transform=ax.get_yaxis_transform(),color=colour,weight='bold',
                va='center',fontsize=10)


def skill():
    a=pd.read_csv(OUT/'rain_spatial.csv')
    a=a[(a.accum_days==1)&(a.subset=='all')]
    s=pd.read_csv(OUT/'soil_spatial.csv')
    s=s[s.subset=='all']
    fig=plt.figure(figsize=(11.8,7.9),facecolor='white')
    fig.text(.028,.941,'Texas 2022   |   Spatial recovery at two scales',fontsize=18,weight='bold')
    fig.text(.028,.897,'Reduction in spatial MSE vs zero contrast (%)     •     Positive values indicate lower error',color=slate,fontsize=11.5)
    fig.text(.028,.832,'A    Daily precipitation against MRMS',fontsize=12.4,weight='bold')
    fig.text(.028,.553,'B    Morning soil moisture against ISMN',fontsize=12.4,weight='bold')
    for x,name,caption,limits,ticks,rain_lim,rain_ticks in [
            (.247,'parent36','Across the 36 km parent',(-1.4,7.6),[0,2,4,6],(-10,18),[-10,-5,0,5,10,15]),
            (.623,'within9','Within 9 km areas',(-2.2,1.25),[-2,-1,0,1],(-14,3),[-12,-8,-4,0])]:
        labels=['P0   MSWEP','P1   CHELSA','P3   CHELSA at 9 km'] if name=='parent36' else []
        ax1=fig.add_axes([x,.624,.26,.15])
        panel(ax1,a[a.scale==name].set_index('method'),['P0','P1','P3'],labels,rain_lim,rain_ticks)
        ax1.set_title(caption,pad=8,loc='left',fontsize=10.5,color=slate)
        labs=['9 km static only','P0   MSWEP','P1   CHELSA','P2   MRMS','P3   CHELSA at 9 km','MRMS at 9 km']
        ax2=fig.add_axes([x,.195,.26,.30])
        panel(ax2,s[s.scale==name].set_index('method'),['S9','P0','P1','P2','P3','MRMS9'],
              labs if name=='parent36' else [],limits,ticks)
        ax2.set_title(caption,pad=8,loc='left',fontsize=10.5,color=slate)
    fig.text(.028,.104,'Points and 95% intervals use 5,000 paired 30-day calendar block resamples. Horizontal scales differ by panel.',color=slate)
    fig.text(.028,.069,'Rainfall uses 365 days and 16 areas. Soil moisture uses 311 days and four areas with multiple sampled pixels.',color=slate)
    fig.text(.028,.034,'All soil estimates share the 9 km soil and elevation pattern. MRMS supplies the rainfall reference in A and an input in B.',color=slate)
    fig.savefig(OUT/'skills.png',dpi=145)
    plt.close(fig)


def example(base):
    fields=load_rain(base)
    dates=pd.read_csv(base/'matches_private.csv.gz',usecols=['date'],parse_dates=['date']).date
    test=pd.DatetimeIndex(dates.unique()).sort_values()
    ix=RAIN_DATES.get_indexer(test-pd.Timedelta(days=1))
    idx=np.argmax((parts(fields['P2'][ix])['within9']**2).mean(1))
    t=ix[idx]
    k=EVAL.get_loc(test[idx])
    y=np.load(base/'soil_1km.npz')
    order=['P2','P0','P1','P3']
    labels=['P2   MRMS','P0   MSWEP','P1   CHELSA','P3   CHELSA at 9 km']
    rain=np.stack([fields[h][t].reshape(36,36) for h in order])
    soil=np.stack([y[h][k].astype(float)-y['sm'][k] for h in order])
    fig=plt.figure(figsize=(12,7.75),facecolor='white')
    fig.text(.025,.941,'The day with the strongest local rainfall contrasts',weight='bold',fontsize=18)
    fig.text(.025,.891,'Texas   |   36 km × 36 km    •    Grid lines separate 9 km areas    •    Each small cell spans about 1 km',color=slate,fontsize=11.5)
    bound=np.ceil(100*np.abs(soil).max())/100
    rmax=np.ceil(rain.max()/10)*10
    cm=colors.LinearSegmentedColormap.from_list('warmcool',['#9c480a','#efb671','#f8f7f4','#7dbdca','#004c6e'])
    for row,(data,bottom,title,cmap,norm,units) in enumerate([
        (rain,.534,f'A    Daily precipitation on {RAIN_DATES[t]:%d %B %Y}','Blues',colors.Normalize(0,rmax),'mm'),
        (soil,.145,f'B    Modelled soil moisture minus the parent mean on {EVAL[k]:%d %B %Y}',cm,
          colors.Normalize(-bound,bound),'m³/m³')]):
        fig.text(.025,bottom+.293,title,weight='bold',fontsize=12)
        for j,field in enumerate(data):
            ax=fig.add_axes([.024+j*.217,bottom,.202,.258])
            im=ax.imshow(field,cmap=cmap,norm=norm,interpolation='nearest')
            for d in (8.5,17.5,26.5):
                ax.axvline(d,color='#465966',lw=.45,alpha=.52)
                ax.axhline(d,color='#465966',lw=.45,alpha=.52)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.spines[:].set_visible(True)
            for s in ax.spines.values():
                s.set_color('#83939f')
                s.set_linewidth(.6)
            ax.set_xlabel(labels[j],labelpad=6,color=navy,weight='bold')
        bar=fig.colorbar(im,cax=fig.add_axes([.899,bottom+.007,.014,.238]))
        bar.ax.set_title(units,pad=9,fontsize=10)
        bar.set_ticks(np.linspace(norm.vmin,norm.vmax,5))
        bar.outline.set_visible(False)
    fig.text(.025,.057,'Selected by the largest within-area MRMS variance among the 311 station-matched rainfall dates. This is a single event.',color=slate,fontsize=9.8)
    fig.text(.025,.025,'Soil maps include the preceding 30 days of rain and a common static term. They are estimates at the same parent mean.',color=slate,fontsize=9.8)
    fig.savefig(OUT/'storm.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    skill()
    example(Path(sys.argv[1]))
