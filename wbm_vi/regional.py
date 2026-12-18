"""Exploratory tests with 2023 calibration in northern REMEDHUS."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from inputs import folder,features,TILES,OUT
from dynamics import fit,simulate
from evaluate import frame,spatial,draws,resample,EST


def north(base):
    p=folder(base,'Spain_N')
    c=loadmat(p/'coarse.mat',simplify_cells=True)
    days=pd.date_range('2023-01-01','2023-12-31')
    t=pd.Index(c['ymd']).get_indexer(days.strftime('%Y%m%d').astype(int))
    assert t.min()>=0
    x,_=features(loadmat(p/'vi.mat',simplify_cells=True),days)
    r=base.parent/'brf36'
    w=np.load(r/'physics_private.npz')
    j=np.flatnonzero(w['cells']==69468).item()
    water=w['wbm'][(days-pd.Timestamp('2020-01-01')).days.values,j].astype(float)
    inv=pd.read_csv(p.parent/'inventory_private.csv')
    inv=inv[(inv.row==69)&(inv.col==468)]
    src=pd.read_csv(r/'inventory_private.csv')
    lookup={Path(s).name:i for i,s in src[src.network=='REMEDHUS'].path.items()}
    # Use all available northern 2023 sites, without a 2024 coverage filter.
    hours=24*(days-pd.Timestamp('2020-01-01')).days.values+c['seconds'][t]/3600
    a=hours.astype(int)
    b=np.ceil(hours).astype(int)
    ys=[]
    pix=[]
    for station in inv.itertuples():
        if station.file not in lookup:continue
        with np.load(r/'hours'/('%05d.npz'%lookup[station.file])) as z:
            assert Path(str(z['path'])).name==station.file
            h=np.full(24*1827,np.nan)
            h[z['ix']]=z['values']
            obs=h[a]+(hours-a)*(h[b]-h[a])
        if not np.isfinite(obs).any():continue
        pix.append(36*int(station.i)+int(station.j))
        ys.append(obs)
    y=pd.DataFrame(ys,index=pix).groupby(level=0).mean().T
    print('Training in Spain',y.shape[1],'pixels',y.notna().sum().sum(),'pixel-days')
    return x,water,y.values,y.columns.to_numpy()


def main(base):
    x,w,y,pix=north(base)
    models={}
    for omit in [-1,*np.unique(TILES[pix])]:
        use=TILES[pix]!=omit
        assert not (TILES[pix[use]]==omit).any()
        models[omit]={name:fit(x[:,pix[use]],w,y[:,use],name)
                      for name in ('joint','bias','rate','persistent')}
        print('Fitted',omit,use.sum(),flush=True)
    rows=[]
    for site in ['Spain_N','Spain_S']:
        d=dict(np.load(base/(site+'_drivers.npz')))
        assert d['date'].min()==20240101
        f,dates=frame(base,site)
        ix=dates.get_indexer(f.date)
        pred={}
        for tile,h in f.groupby('tile'):
            omit=tile if site=='Spain_N' and tile in models else -1
            for name,coef in models[omit].items():
                if (omit,name) not in pred:
                    pred[omit,name]=simulate(d['x'],d['w'],d['m'],float(d['phi']),coef,name)
                f.loc[h.index,'reg_'+name]=pred[omit,name][ix[h.index],h.pixel.values]
        wts=draws(dates)
        for scope in ['parent','local']:
            local=scope=='local'
            loss,_=spatial(f,local)
            before=resample(loss,dates,wts)
            g=f.copy()
            for name in models[-1]:g[name]=g['reg_'+name]
            loss,_=spatial(g,local)
            after=resample(loss,dates,wts)
            for name in models[-1]:
                e=after[:,EST.index(name)]
                for ref in ('coarse',name):
                    parent=before[:,EST.index(ref)]
                    skill=1-e/parent
                    lo,hi=np.quantile(skill[1:],[.025,.975])
                    rows.append(dict(site=site,scope=scope,method=name,reference=(
                        'coarse' if ref=='coarse' else 'Texas_coefficients'),
                        rmse=np.sqrt(e[0]),ref_rmse=np.sqrt(parent[0]),skill=skill[0],lo=lo,hi=hi))
    out=pd.DataFrame(rows)
    out.to_csv(OUT/'regional.csv',index=False,float_format='%.10g')
    print(out.query("method=='joint'").round(5).to_string(index=False))


if __name__=='__main__':
    main(Path(sys.argv[1]))
