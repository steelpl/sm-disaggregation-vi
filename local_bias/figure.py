"""Plot blind spatial transfer and the contribution of vegetation at each network."""
from base import OUT,pd,np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


def plot():
    a=pd.read_csv(OUT/'scores.csv').query("period=='summer' and scope=='spatial'")
    b=pd.read_csv(OUT/'networks.csv').query("scope=='spatial'")
    left=[('Soil only','soil'),('Soil and terrain','land'),('3 years of NDVI','vi'),('Land + 1 year of NDVI','land_last'),
          ('Land + 3 years of NDVI','combined'),('With donor calibration','nested')]
    right=[('All new networks','external'),('SNOTEL','SNOTEL'),('SOILSCAPE','SOILSCAPE'),
           ('XMS-CAT','XMS-CAT'),('REMEDHUS (repeat)','repeat')]
    primary=[(label,a[(a.model==model)&(a.reference=='common')].iloc[0]) for label,model in left]
    joined=pd.concat([a,b]).query("model=='combined' and reference=='land'")
    detail=[(label,joined[joined.group==key].iloc[0]) for label,key in right]
    ink,muted='#162F44','#4D6575'
    plt.rcParams.update({'font.size':10.5,'font.family':'DejaVu Sans','text.color':ink,
                         'axes.labelcolor':muted,'xtick.color':muted,'ytick.color':ink})
    fig=plt.figure(figsize=(13.3,5.95),facecolor='white')
    fig.text(.033,.91,'Can vegetation and terrain predict local soil moisture offsets?',fontsize=18.4,weight='bold')
    fig.text(.033,.84,'June to September 2024    /    Entire target network excluded from fitting    /    Positive values indicate lower error',color=muted,fontsize=11)
    for i,(data,title,sub) in enumerate([
        (primary,'A   Predictions at new sites','Compared with the common-rate model'),
        (detail,'B   Contribution of three-year NDVI','Land and NDVI compared with soil and terrain alone')]):
        x=.034+.485*i
        fig.text(x,.731,title,weight='bold',fontsize=13.2)
        fig.text(x,.675,sub,color=muted,fontsize=10.4)
        ax=fig.add_axes([x+.146,.244,.228,.385])
        vals=np.array([[r.skill,r.lo,r.hi] for _,r in data])*100
        lo=min(0.,np.min(vals));hi=max(0.,np.max(vals))
        pad=.09*max(hi-lo,1.)
        ax.set_xlim(lo-pad,hi+pad)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        top=len(data)-1
        ax.set_ylim(-.55,top+.55)
        ax.set_yticks(list(range(top,-1,-1)),[v[0] for v in data],fontsize=10)
        ax.tick_params(length=0,pad=6)
        ax.spines[:].set_visible(False)
        ax.grid(axis='x',color='#E4EBEF',lw=1)
        ax.axvline(0,color=muted,lw=1.1)
        for j,(m,l,h) in enumerate(vals):
            tint='#006E67' if l>0 else '#B14429' if h<0 else '#4B6A8A'
            ax.hlines(top-j,l,h,lw=2.2,color=tint)
            ax.vlines([l,h],top-j-.10,top-j+.10,lw=1.5,color=tint)
            ax.plot(m,top-j,'o',markersize=7,color=tint)
            ax.text(1.04,top-j,f'{m:+.2f}%' if abs(m)>=.005 else '0.00%',color=tint,weight='bold',va='center',
                    transform=ax.get_yaxis_transform(),fontsize=10.4)
        ax.set_xlabel('Spatial MSE reduction (%)',labelpad=8)
    fig.text(.033,.080,'The main test uses 5,145 pixel-days across nine 36 km parents. Bars show 95% time-block intervals at fixed sites.',color=muted,fontsize=9.9)
    fig.text(.033,.035,'Donor calibration estimates a multiplier using only training networks. REMEDHUS is a separate test at previously studied sites.',color=muted,fontsize=9.9)
    fig.savefig(OUT/'transfer.png',dpi=155)
    plt.close(fig)


if __name__=='__main__':plot()
