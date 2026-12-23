"""Draw the summary from aggregate tables alone."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
NAVY, MUTED, TEAL, ORANGE = '#132E43','#486477','#007567','#B84A22'


def main():
    table = pd.read_csv(OUT/'summary.csv')
    rows = table[(table['sample']=='expanded')&(table.method=='scaled')]
    alpha = pd.read_csv(OUT/'fit.csv').query('block_days==30').iloc[0].alpha
    info = pd.read_csv(OUT/'decomposition.csv')
    data = info[(info['sample']=='expanded')&(info.method=='scaled')].iloc[0]
    fig = plt.figure(figsize=(11.7,7.1),facecolor='white')
    def label(x,y,value,sz=11,c=NAVY,bold=False,ha='left'):
        fig.text(x,y,value,ha=ha,va='center',fontsize=sz,color=c,
                 fontweight='bold' if bold else 'normal')
    label(.047,.937,'Does one amplitude correction transfer beyond Texas?',19,NAVY,True)
    label(.047,.88,f'TxSON 2022 training     /     fixed α = {alpha:.3f}     /     non-Texas ISMN tests in summer 2023 and 2024',11.8,MUTED)
    label(.047,.794,'A   Daily soil moisture contrasts within 9 km tiles',14,NAVY,True)
    label(.047,.448,'B   Other targets compared with M1',14,NAVY,True)
    def panel(top,spec,lo,hi,ticks):
        step = .059
        ax = fig.add_axes([.38,top-len(spec)*step,.343,len(spec)*step])
        ax.set(xlim=(lo,hi),ylim=(len(spec)-.5,-.5),yticks=[])
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}%'.replace('-','−')))
        ax.tick_params(axis='x',length=0,pad=6,labelsize=9.5,colors=MUTED)
        ax.spines[:].set_visible(False)
        ax.grid(axis='x',lw=.9,color='#E1E8EB')
        ax.axvline(0,color='#607988',lw=1.3)
        label(.34,top+.013,'Cells',10,MUTED,ha='right')
        label(.761,top+.013,'MSE reduction  [95% CI]',10,MUTED)
        for j,(name,target,scale,ref) in enumerate(spec):
            v = rows[(rows.metric==target)&(rows.scale==scale)&(rows.reference==ref)]
            assert len(v)==1
            r = v.iloc[0]
            central,left,right = 100*r.skill,100*r.lo,100*r.hi
            y = top-step*(j+.5)
            color = TEAL if central>=0 else ORANGE
            label(.047,y,name,11.3)
            label(.34,y,str(int(r.parents)),11,MUTED,ha='right')
            ax.plot([left,right],[j,j],lw=2.3,color=color,solid_capstyle='round')
            ax.scatter(central,j,color=color,s=85,edgecolor='white',linewidth=1.3,zorder=4)
            label(.761,y,f'{central:+.1f}%  [{left:+.1f}, {right:+.1f}]'.replace('-','−'),11.3,color)
    panel(.738,[('Against M1','level','local2','M1'),('Against M2','level','local2','M2'),
                ('Against uniform allocation','level','local2','uniform')],-10,40,[-10,0,10,20,30,40])
    panel(.392,[('Anomaly within 9 km','anomaly','local2','M1'),
                ('Daily change within 9 km','change','local2','M1'),
                ('Storm change within 9 km','storm','local2','M1'),
                ('Daily change at stations','change','point','M1')],-22,32,[-20,-10,0,10,20,30])
    label(.047,.065,'Positive values favour the corrected map. Intervals resample 36 km cells 5,000 times at the fixed Texas coefficient.',10.4,MUTED)
    label(.047,.029,f'Against M1 in panel A, time-varying errors contributed {100*data.varying_gain_vs_M1:+.2f} points and persistent errors {100*data.fixed_gain_vs_M1:+.2f} points.'.replace(' -2',' −2'),10.4,MUTED)
    fig.savefig(OUT/'comparison.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    main()
