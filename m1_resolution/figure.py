"""Two distinct tests of local information, reproducible from primary.csv."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
INK,GRAY,BLUE,TEAL = '#142E43','#476176','#316683','#007367'


def main():
    t = pd.read_csv(OUT/'primary.csv').sort_values('fine',ascending=False)
    fig = plt.figure(figsize=(11.5,6.9),facecolor='white')
    def label(x,y,s,c=INK,size=11,weight='normal',ha='left'):
        fig.text(x,y,s,color=c,fontsize=size,fontweight=weight,ha=ha,va='center')
    label(.05,.94,'How much spatial detail does M1 recover?',size=20,weight='bold')
    label(.05,.88,'One daily 1 km moisture field aggregated to coarser grids    /    Non-Texas ISMN    /    Summers 2023 and 2024',GRAY,11.3)
    def panel(top,corr):
        title = ('A   Agreement with observed spatial contrasts' if corr else
                 'B   Spatial MSE reduction relative to the coarser map')
        label(.05,top+.075,title,size=14,weight='bold')
        label(.05,top+.017,'Finer grid in block',GRAY,10)
        label(.25,top+.017,'Cells',GRAY,10,ha='right')
        label(.71,top+.017,'r  [95% interval]' if corr else 'MSE reduction  [95% interval]',GRAY,10)
        label(.95,top+.017,'Adj. p',GRAY,10,ha='right')
        step = .063
        ax = fig.add_axes([.285,top-3*step,.39,3*step])
        ticks = [-.4,-.2,0,.2,.4] if corr else [-60,-40,-20,0,20]
        ax.set(ylim=(2.5,-.5),xlim=(-.5,.5) if corr else (-65,25),yticks=[])
        ax.set_xticks(ticks,[(f'{v:g}' if corr else f'{v:g}%').replace('-','−') for v in ticks])
        ax.tick_params(length=0,labelsize=10,colors=GRAY,pad=4)
        ax.spines[:].set_visible(False)
        ax.grid(axis='x',color='#DEE7EC',lw=.95)
        ax.axvline(0,color='#7695A3',lw=1.3)
        for j,r in enumerate(t.itertuples()):
            y = top-step*(j+.5)
            p = r.holm_info if corr else r.holm_mse
            color = TEAL if p<.05 else BLUE
            weight = 'bold' if p<.05 else 'normal'
            if corr:
                m,lo,hi = r.r,r.r_lo,r.r_hi
                desc = f'{m:.3f}  [{lo:.3f}, {hi:.3f}]'
            else:
                m,lo,hi = r.skill*100,r.lo*100,r.hi*100
                desc = f'{m:+.1f}%  [{lo:+.1f}, {hi:+.1f}]'
            ax.plot([lo,hi],[j,j],c=color,lw=2.6,solid_capstyle='round')
            ax.scatter(m,j,c=color,s=82,edgecolor='white',linewidths=1.3,zorder=4)
            label(.05,y,f'{r.fine} km in {r.coarse} km',color,11.6,weight)
            label(.25,y,str(r.parents),GRAY,11,ha='right')
            label(.71,y,desc.replace('-','−'),color,10.8)
            label(.95,y,f'{p:.4f}',color,10.9,weight,ha='right')
    panel(.72,True)
    panel(.37,False)
    label(.05,.079,'Positive values favour the finer map. Intervals are pointwise, based on 5,000 resamples of 36 km cells.',GRAY,10.4)
    label(.05,.041,'One-sided sign-flip tests use whole cells. Holm adjustment covers the three comparisons separately in each panel.',GRAY,10.4)
    fig.savefig(OUT/'comparison.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    main()
