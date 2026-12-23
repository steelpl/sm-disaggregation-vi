"""Forest plots based exclusively on the public summaries."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent/'results'
INK,GRAY,TEAL,RUST,BLUE = '#162F43','#456074','#007565','#B05325','#245890'


def row(key,**conds):
    data = pd.read_csv(OUT/f'{key}.csv')
    for col,val in conds.items():
        data = data[data[col]==val]
    assert len(data)==1
    return data.iloc[0]


def panel(fig,y,title,labels,vals,colors,scale):
    fig.text(.055,y,title,color=INK,weight='bold',fontsize=14)
    top = y-.045
    height = len(vals)*.054
    ax = fig.add_axes([.391,top-height,.345,height])
    ax.set(xlim=(-1,1),ylim=(len(vals)-.5,-.5),yticks=[])
    ax.spines[:].set_visible(False)
    ax.set_xticks([-1,-.5,0,.5,1],['−1','−0.5','0','0.5','1'] if scale==1 else
                  ['−100%','−50%','0','50%','100%'])
    ax.tick_params(colors=GRAY,length=0,pad=4,labelsize=10)
    ax.grid(axis='x',color='#DDE7EA',lw=1)
    ax.axvline(0,color='#7793A1',lw=1.3)
    fig.text(.353,top+.005,'n',size=10,ha='right',color=GRAY)
    fig.text(.773,top+.005,'Rank correlation  [95% CI]' if scale==1 else 'MSE reduction  [95% CI]',size=10,color=GRAY)
    for i,(lab,r,color) in enumerate(zip(labels,vals,colors)):
        val = r.rho if scale==1 else r.skill
        ax.plot([r.lo,r.hi],[i,i],color=color,lw=2.5,solid_capstyle='round')
        ax.scatter([val],[i],s=83,c=color,edgecolors='white',linewidth=1.2,zorder=4)
        yt = top-(i+.5)*.054
        fig.text(.055,yt,lab,va='center',size=11.3,color=INK)
        count = r['n'] if 'n' in r else r['events'] if 'events' in r else r['tile_events']
        fig.text(.353,yt,str(int(count)),ha='right',va='center',size=11,color=GRAY)
        value = (f'{val:.2f}  [{r.lo:.2f}, {r.hi:.2f}]' if scale==1 else
                 f'{val*100:+.1f}%  [{r.lo*100:+.1f}, {r.hi*100:+.1f}]')
        fig.text(.773,yt,value.replace('-','−'),size=11,va='center',color=color)


def main():
    def annual(t):
        return row('persistence',test='primary',target=t)
    def score(test,m,r):
        return row('prediction' if test!='controls' else 'controls',test=test,
                   model=m,reference=r,period='2023_24')
    fig = plt.figure(figsize=(11.8,8.2),facecolor='white')
    fig.text(.055,.94,'Soil moisture response to isolated rainfall',fontsize=20,weight='bold',color=INK)
    fig.text(.055,.897,'MRMS Pass 2 and ISMN at 5 cm    /    June to September 2021–2024    /    23 non-Texas 36 km cells',
             size=11.6,color=GRAY)
    panel(fig,.825,'A    Agreement across years and with mapped depth',
          ['Signed response, adjacent years','Apparent depth, adjacent years',
           'Positive events only, adjacent years','M2 depth vs apparent depth'],
          [annual('signed_gain'),annual('positive_depth'),row('event_depths',predictor='previous_depth'),
           row('associations',test='primary',predictor='Z2',target='Z',scale='pooled')],
          [TEAL,RUST,RUST,BLUE],1)
    panel(fig,.485,'B    Error reduction relative to the second method, 2023–2024',
          ['M2 vs M1, event response','M2 vs M1, daily WBM','M2 vs M1, daily spatial differences',
           'Site history vs M2, event response','Site vs regional history, event response'],
          [score('primary','m2_1','m1_1'),score('daily','z1','m1'),
           row('daily_spatial',model='z1',reference='m1',period='2023_24'),
           score('history','previous','m2_1'),score('controls','previous','regional')],
          [BLUE,BLUE,BLUE,TEAL,TEAL],100)
    fig.text(.055,.091,'A   The first three rows count station-year pairs. The final row counts 1 km pixels.',color=GRAY,size=10.5)
    fig.text(.055,.061,'B   Rows count station events, daily windows or shared tile events. All use 1 km rain. Positive values favour the first method.',color=GRAY,size=10.5)
    fig.text(.055,.031,'Intervals resample 36 km cells 5,000 times. Regional history excludes the target cell.',color=GRAY,size=10.5)
    fig.savefig(OUT/'comparison.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    main()
