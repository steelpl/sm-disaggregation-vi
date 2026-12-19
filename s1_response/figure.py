"""Plot pair counts and differences for the same-day ISMN reference."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent/'results'
scores = pd.read_csv(OUT/'scores.csv')
x = scores.query("cohort=='combined' and reference=='matched' and scope=='within9'")
main = x.query("year==2024").set_index('method')
r = main.loc['response']
z = x.query("method=='response'").set_index('year')
ink,gray,green,brick,pale,grid = '#142f46','#465f73','#007769','#af5029','#507e97','#dfe7ed'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':ink,
                     'xtick.color':gray,'ytick.color':gray})
fig = plt.figure(figsize=(12.4,7.25),facecolor='white')
def rule(y):
    fig.add_artist(Line2D([.04,.96],[y,y],lw=1.1,color=grid))

fig.text(.04,.924,'Does the radar response to rain identify the wetter pixel?',
         size=20,weight='bold')
fig.text(.04,.871,'ISMN   /   Summer surface moisture   /   Pairs of 1 km pixels in the same 9 km tile',
         color=gray,size=12)
rule(.833)
fig.text(.04,.767,'A    Correctly ordered pairs in 2024',size=14,weight='bold')
fig.text(.552,.767,'B    Change from long-term VV',size=14,weight='bold')
fig.text(.04,.717,'All methods used the same 23 pairs in 20 parent cells.',color=gray,size=10.5)
fig.text(.552,.717,'Percentage points with 95% bootstrap intervals',color=gray,size=10.5)
a = fig.add_axes([.191,.295,.30,.371])
entries = [('Combined response',r.wins,green),('Retained signal',main.loc['retained','wins'],green),
           ('Initial increase',main.loc['lift','wins'],pale),('Change during drying',main.loc['loss_signed','wins'],pale),
           ('Long-term VV',r.vv_wins,ink),('SoilGrids',r.soil_wins,brick)]
for j,(label,w,col) in enumerate(entries):
    y = 5-j
    pct = w/r.pairs*100
    a.barh(y,pct,height=.59,color=col)
    a.text(-2,y,label,va='center',ha='right',size=10.3,weight='bold' if not j else 'normal')
    a.text(pct-1.8,y,f'{int(w)}/23',va='center',ha='right',color='white',weight='bold',size=10)
    a.text(pct+1.6,y,f'{pct:.1f}%',va='center',color=col,weight='bold',size=10.3)
a.set_xlim(0,80)
a.set_ylim(-.5,5.5)
a.set_xticks([0,20,40,60,80],['0','20','40','60','80%'])
a.axhline(1.5,color=grid,lw=.9)
b = fig.add_axes([.63,.295,.326,.371])
b.set_xlim(-55,60)
b.set_xticks([-50,-25,0,25,50],['−50','−25','0','+25','+50'])
b.set_ylim(-.5,2.5)
b.axvline(0,color=ink,lw=1.1)
for y,yr in enumerate([2022,2023,2024]):
    g = z.loc[yr]
    color = green if g.gain_vv>=0 else brick
    b.text(-59,y+.04,str(yr),ha='right',va='center',size=11,weight='bold')
    b.text(-59,y-.20,f'{int(g.pairs)} pairs',ha='right',va='center',size=9.5,color=gray)
    b.plot([100*g.vv_low,100*g.vv_high],[y,y],color=color,lw=2.4)
    b.scatter(100*g.gain_vv,y,s=100,color=color,edgecolor='white',lw=1.2,zorder=3)
    b.text(100*g.gain_vv,y+.17,f'{100*g.gain_vv:+.1f}',ha='center',va='bottom',color=color,
           size=11,weight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=.3))
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=grid,lw=.8)
    ax.spines[:].set_visible(False)
    ax.set_yticks([])
    ax.tick_params(length=0,pad=8,labelsize=10)
rule(.213)
fig.text(.04,.154,'Combined response',size=11.2,weight='bold')
fig.text(.203,.154,'The mean of the recent-rain and drying-stage VV medians, minus the dry baseline.',size=10.7)
fig.text(.04,.098,'Interpreting the gain',size=11.2,weight='bold')
fig.text(.203,.098,'Positive values favor the combined response. Each interval includes zero.',size=10.7)
fig.text(.203,.046,'Intervals resample entire 36 km parents. Eligible pairs vary by summer.',size=10.7,color=gray)
fig.savefig(OUT/'comparison.png',dpi=136)
plt.close(fig)
