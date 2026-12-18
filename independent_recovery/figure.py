"""Publication figure from aggregate results only."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from inventory import OUT,pd


def main():
    c=pd.read_csv(OUT/'comparisons.csv').query("group=='external' and subset=='daily' and model=='vv'")
    a=pd.read_csv(OUT/'offset_transfer.csv').query("group=='external' and scope=='spatial'")
    h=pd.read_csv(OUT/'history.csv').query("group=='external' and scope=='spatial'")
    def radar(scope,reference='common'):
        return c[(c.scope==scope)&(c.reference==reference)].iloc[0]
    left=[('Within 36 km',radar('spatial')),('Within 9 km',radar('within9')),
          ('Daily change',radar('change')),('Vs. previous pass',radar('spatial','lag'))]
    right=[('Land properties',a.query("model=='network_out_land'").iloc[0]),
           ('Radar statistics',a.query("model=='network_out_vv'").iloc[0]),
           ('Land and radar',a.query("model=='network_out_land_vv'").iloc[0]),
           ('Same-pixel history',h.query("period=='previous_summer'").iloc[0])]
    ink='#142F48'
    muted='#456078'
    plt.rcParams.update({'font.size':10.5,'font.family':'DejaVu Sans','text.color':ink,
                         'axes.labelcolor':muted,'xtick.color':muted,'ytick.color':ink})
    fig=plt.figure(figsize=(12.8,5.65),facecolor='white')
    fig.text(.035,.92,'Can radar recover local soil moisture differences?',weight='bold',fontsize=19)
    fig.text(.035,.85,'Three new ISMN networks   /   44 nominal 1 km pixels   /   2024 summer   /   Positive values indicate lower error',color=muted,fontsize=11)
    for i,(data,limits,ticks,title,sub) in enumerate([
        (left,(-1,1),[-1,-.5,0,.5,1],'A    Daily radar correction','June to September   |   All eligible mornings'),
        (right,(-12,48),[-10,0,10,20,30,40],'B    Persistent offset correction','July to September   |   Same 3,884 pixel-days')]):
        x=.035+.484*i
        fig.text(x,.73,title,weight='bold',fontsize=13.4)
        fig.text(x,.675,sub,color=muted,fontsize=10.3)
        ax=fig.add_axes([x+.126,.25,.255,.38])
        ax.set_xlim(limits)
        ax.set_xticks(ticks)
        ax.set_ylim(-.6,3.6)
        ax.set_yticks([3,2,1,0],[v[0] for v in data],fontsize=10)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=7)
        ax.grid(axis='x',color='#E5EBF0',lw=1)
        ax.axvline(0,color=muted,lw=1.2)
        for j,(_,v) in enumerate(data):
            mid,lo,hi=100*v.skill,100*v.lo,100*v.hi
            shade='#006C69' if lo>0 else '#B2462A' if hi<0 else '#527493'
            ax.errorbar(mid,3-j,xerr=[[mid-lo],[hi-mid]],fmt='o',color=shade,markersize=7,capsize=4,lw=2)
            ax.text(1.035,3-j,f'{mid:+.2f}%',color=shade,weight='bold',va='center',transform=ax.get_yaxis_transform())
        ax.set_xlabel('Spatial MSE reduction (%)',labelpad=8)
    fig.text(.035,.084,'Reference is the common-rate model except for the previous-pass comparison. Bars show 95% time-block intervals at fixed sites.',fontsize=9.6,color=muted)
    fig.text(.035,.035,'Panel B excludes the target network from training for the first three models. The last uses 2023 in situ data at the target pixels.',fontsize=9.6,color=muted)
    fig.savefig(OUT/'validation.png',dpi=155)
    plt.close(fig)


if __name__=='__main__':main()
