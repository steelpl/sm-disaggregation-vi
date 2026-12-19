"""Build strictly lagged HLS features and cache QA-screened scenes on the analysis host."""
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'local_bias'))
from base import labels, TX
from scenes import query,tiles
from supplement import coverage
from acquire import assets, main as acquire
from optics import geometry,value

OUT = HERE/'results'


def choose(b):
    # Reuse CMR records and the geometry of the frozen 2024 cells.
    prior = b.parent/'l4_recovery'
    tasks = {}
    for c in labels(b).cell:
        if c == TX:
            continue
        for k in tiles(c):
            for sensor in ['S30','L30']:
                tasks.setdefault((k,(2024,),sensor),[]).append(c)
    parts = []
    for task,parents in tasks.items():
        d = pd.DataFrame(query(prior,task))
        d['parents'] = '|'.join(map(str,parents))
        foot = coverage(prior,(d.tile.iloc[0],task[-1],2024,2024))
        parts.append(d.merge(foot,on='scene',validate='one_to_one'))
    z = pd.concat(parts,ignore_index=True)
    assert z.scene.is_unique
    z['month'] = z.date.str[:7]
    z['part'] = np.minimum((z.date.str[-2:].astype(int)-1)//10,2)
    # First acceptable scene, with no knowledge of later clear days. Never use the same day.
    eligible = z[(z.date>='2024-04-01') & (z.date<'2024-10-01') &
                 (z.footprint>=75.) & (z.cloud<=35.)]
    picks = eligible.sort_values(['tile','date','cloud','scene']).drop_duplicates(['tile','month','part'])
    assert picks.tile.nunique()==14
    picks.to_csv(b/'scenes_private.csv',index=False)
    picks[['tile','date','scene','sensor','cloud','footprint']].to_csv(OUT/'hls.csv',index=False)
    cache = assets(prior)
    need = picks[~picks.NDVI.map(lambda u:u.split('/')[-1] in cache) |
                 ~picks.Fmask.map(lambda u:u.split('/')[-1] in cache)]
    need.to_csv(b/'new_private.csv',index=False)
    print(len(picks),'selections',len(need),'new scenes',flush=True)
    return picks


def aggregate(b,picks):
    prior = b.parent/'l4_recovery'
    cache = {**assets(prior),**assets(b)}
    for c in labels(b).cell:
        if c == TX:
            continue
        d = picks[picks.parents.str.split('|',regex=False).map(lambda ids:str(c) in ids)]
        routes,_ = geometry(c,d,cache)
        calendar = pd.date_range('2024-04-01','2024-09-30')
        v = np.zeros((len(calendar),1296))
        with ThreadPoolExecutor(3) as pool:
            for row,(_,a,_) in zip(d.itertuples(),pool.map(lambda row:value(row,cache,routes),d.itertuples())):
                v[calendar.get_loc(pd.Timestamp(row.date))]+=a
        assert v.max()<=1
        v[v==0] = np.nan
        np.savez_compressed(b/f'clear_{c}.npz',v=v,ymd=calendar.strftime('%Y%m%d').astype(int).to_numpy())
        print(c,'valid acquisitions per pixel',np.percentile(np.isfinite(v).sum(0),[5,50,95]))


if __name__ == '__main__':
    b = Path(sys.argv[1])
    picks = choose(b)
    acquire(b,'new_private.csv')
    aggregate(b,picks)
