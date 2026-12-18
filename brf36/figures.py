"""Paired 36 km skill and mean drydown on the same windows."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from stations import OUT

INK='#19354C'
GREY='#566C7D'
ORANGE='#BD5933'
GREEN='#08776B'
BLUE='#375FA4'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':INK,
                     'xtick.color':GREY,'ytick.color':INK,'font.size':10,'savefig.dpi':150})


def draw():
    paired=pd.concat([pd.read_csv(OUT/(k+'.csv')) for k in ['paired','shapes']])
    d=paired.query("sample=='primary' and reference=='raw'")
    profile=pd.read_csv(OUT/'profile.csv').pivot(index='day',columns='method',values='decline')
    f,(a,b)=plt.subplots(1,2,figsize=(11.0,4.75),gridspec_kw={'width_ratios':[.97,1.13]})
    f.subplots_adjust(left=.078,right=.97,top=.72,bottom=.24,wspace=.56)
    f.text(.02,.903,'Fitting the drydown improves decline estimates but can shift moisture levels',size=14.4,weight='bold')
    f.text(.02,.817,'36 km SMAP with PGMN fills    /    2023 and 2024    /    1,777 windows across six ISMN networks',color=GREY,size=10.6)
    for ax in [a,b]:
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=5)
    a.set_title('Mean decline from day 0 (m³/m³)',loc='left',size=11,weight='bold',pad=10)
    for i,(key,label,color) in enumerate([('ground','ISMN',INK),('raw','Merged',ORANGE),
                                          ('brf','BRF',BLUE),('WBM','WBM',GREEN)]):
        a.plot(profile.index,profile[key],marker=['o','o','o','s'][i],lw=2.1,ms=4.8,
               label=label,color=color,ls='--' if key=='WBM' else '-')
    a.grid(axis='y',color='#DBE5E9',lw=.7)
    a.legend(frameon=False,ncol=2,loc='upper left',fontsize=9)
    a.set_ylim(-.002,.07)
    a.set_xticks(range(5))
    a.set_xlabel('Days after onset')
    a.set_yticks([0,.02,.04,.06])
    b.set_title('MSE reduction vs. merged (%)',loc='left',size=11,weight='bold',pad=10)
    methods=['curve','brf','rate_only','flat','wbm_shape','typical','gap_shape']
    labels=['Fitted curve','BRF','Rate only','Flat mean','WBM shape','Typical shape','WBM gaps']
    b.set_yticks(range(len(labels)),labels)
    b.set_ylim(len(labels)-.5,-.65)
    b.set_xlim(-34,78)
    b.grid(axis='x',color='#DBE5E9',lw=.7)
    b.axvline(0,color=INK,lw=1.)
    b.axhline(2.5,color='#A4B3BF',ls=':',lw=1.)
    for metric,lab,color,shift in [('level','Moisture, days 1 to 4',ORANGE,-.145),
                                    ('decline4','Four-day decline',GREEN,.145)]:
        t=d[d.metric==metric].set_index('method').loc[methods]
        y=np.arange(len(t))+shift
        b.hlines(y,100*t.lo,100*t.hi,color=color,lw=2.1)
        b.scatter(100*t.skill,y,label=lab,s=32,color=color,linewidths=.6,edgecolor='white',zorder=4)
    b.legend(loc='upper center',bbox_to_anchor=(.47,-.1),frameon=False,ncol=2,fontsize=9)
    f.text(.02,.045,'Lines around the points span 95% of paired spatial block draws. The four lower methods preserve the five-day merged mean.',fontsize=9.5,color=GREY)
    f.savefig(OUT/'skill.png')
    plt.close(f)


if __name__=='__main__':
    draw()
