"""Measure effective log rates with the same ISMN stations across all five mornings."""
import sys
from inventory import np,pd,Path
from screen import DAYS
from windows import station_data
from evaluate import labels,publish

MODELS=['common','transfer','vv','lag']


def events(base,c,inventory):
    src=np.load(base/f'obs_{c}_private.npz')
    p=src['pix']
    stations=[station_data(base/'subset',inventory[inventory.pixel==u],src['seconds']) for u in p]
    z=np.load(base/f'rain_{c}.npz')
    t=z['ix']
    dates=DAYS[t]
    rain=z['rain']
    a=rain.mean(1)
    maps=dict(np.load(base/f'maps_{c}.npz'))
    candidates=[]
    for i in np.flatnonzero((a>5)&(dates.month>=6)&(dates.month<=9)):
        if dates[i].day>26 and dates[i].month==9:continue
        if not (a[i+1:i+5]<=2).all():continue
        idx=t[i:i+5]
        yr=dates[i].year
        obs=np.full((len(p),5),np.nan)
        for j,x in enumerate(stations):
            y=x[:,idx]
            valid=np.isfinite(y).all(1)
            if valid.any():obs[j]=np.mean(y[valid],0)
        ok=np.isfinite(obs).all(1)&(obs.min(1)>0)
        data={'observed':obs}
        if yr==2024:
            k=pd.Index(maps['ix']).get_indexer(idx)
            assert k.min()>=0
            if not maps['good'][k].all():continue
            for method in MODELS:
                data[method]=maps[method][k][:,p].T
                ok&=(data[method][:,[0,4]].min(1)>0)
        for local in [False,True]:
            keep=ok.copy()
            if local:keep&=(rain[i,p]>5)&(rain[i+1:i+5,p]<=2).all(0)
            if keep.sum()<3:continue
            for j in np.where(keep)[0]:
                row=dict(cell=c,year=yr,day=t[i],pixel=p[j],screen='local' if local else 'parent')
                for name,b in data.items():
                    row[name+'_rate']=np.log(b[j,0]/b[j,4])/4.
                    row[name+'_drop']=b[j,0]-b[j,4]
                    row[name+'_level']=b[j,0]
                candidates.append(row)
    return candidates


def score(df,x,y):
    v=[];cnt=0
    for _,a in df.groupby(['cell','day']):
        if len(a)<3:continue
        obs=a[y].to_numpy()
        sim=a[x].to_numpy()
        e=obs-obs.mean()
        f=sim-sim.mean()
        cnt+=len(e)
        v.append([np.mean(e**2),np.mean(f**2),np.mean(e*f),np.mean((e-f)**2)])
    if not v:return {}
    v=np.array(v)
    yy,xx,xy,err=v.mean(0)
    rng=np.random.default_rng(20261218)
    boot=v[rng.integers(len(v),size=(5000,len(v)))].mean(1)
    lo,hi=np.quantile(1-boot[:,3]/boot[:,0],[.025,.975])
    return dict(storms=len(v),pixel_events=cnt,ref_rmse=np.sqrt(yy),rmse=np.sqrt(err),
           r=xy/np.sqrt(xx*yy) if xx>0 else np.nan,rms_ratio=np.sqrt(xx/yy),
           skill=1-err/yy,lo=lo,hi=hi)


def main(base):
    tab=labels(base)
    inv=pd.read_csv(base/'subset'/'inventory_private.csv',dtype={'station':str})
    rows=[]
    for row in tab[tab.role!='donor'].itertuples():
        group=inv[(inv.cell==row.cell)&(inv.network==row.network)]
        rows.extend(events(base,row.cell,group))
    d=pd.DataFrame(rows).merge(tab[['cell','role','network']])
    d.to_csv(base/'storms_private.csv',index=False)
    out=[]
    for (role,screen),g in d.groupby(['role','screen']):
        for target in ['level','drop','rate']:
            col='observed_'+target
            prior=g[g.year==2023].copy()
            prior['prior']=prior[col]-prior.groupby(['cell','day'])[col].transform('mean')
            prior=prior.groupby(['cell','pixel'],as_index=False).agg(prior=('prior','mean'),count=('prior','size'))
            test=g[g.year==2024].merge(prior,how='left',on=['cell','pixel'])
            for key in MODELS+['prior','prior2']:
                sub=test
                if key.startswith('prior'):
                    sub=sub[sub['count']>=(2 if key=='prior2' else 1)]
                    sub=sub[sub.groupby(['cell','day']).pixel.transform('size')>=3]
                q=score(sub,'prior' if key.startswith('prior') else key+'_'+target,col)
                if q:out.append(dict(group=role,screen=screen,quantity=target,model=key,parents=sub.cell.nunique(),**q))
    f=pd.DataFrame(out)
    publish(f,'drydowns')
    print(f.query("group=='external' and quantity=='rate'").round(5).to_string(index=False))


if __name__=='__main__':main(Path(sys.argv[1]))
