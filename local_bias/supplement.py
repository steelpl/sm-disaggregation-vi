"""Identify partial-swath monthly picks. Add one near-full tile only to fill missing pixels."""
import time,sys
from concurrent.futures import ThreadPoolExecutor
import requests
from base import Path,pd,np,labels,publish
from acquire import main as acquire,assets
from optics import geometry,value


def coverage(base,task):
    tile,sensor,first,last=task
    file=base/'cmr'/f'footprint_{tile}_{sensor}.csv'
    if file.exists():return pd.read_csv(file)
    url='https://cmr.earthdata.nasa.gov/search/granules.umm_json'
    params={'short_name':f'HLS{sensor}_VI','version':'2.0','page_size':2000,
        'producer_granule_id':f'HLS-VI.{sensor}.{tile}.*','options[producer_granule_id][pattern]':'true',
        'temporal':f'{first}-01-01T00:00:00Z,{last}-12-31T23:59:59Z'}
    for i in range(5):
        try:
            a=requests.get(url,params=params,timeout=90)
            a.raise_for_status()
            doc=a.json()
            assert len(doc['items'])==doc['hits'] and len(doc['items'])>0
            break
        except (requests.RequestException,ValueError,AssertionError):
            if i==4:raise
            time.sleep(2**i)
    out=[]
    for e in doc['items']:
        g=e['umm']
        d={r['Name']:r['Values'][0] for r in g['AdditionalAttributes'] if r.get('Values')}
        out.append(dict(scene=g['GranuleUR'],footprint=float(d['SPATIAL_COVERAGE'])))
    df=pd.DataFrame(out)
    df.to_csv(file,index=False)
    print(tile,sensor,len(df),flush=True)
    return df


def choose(base):
    choices=pd.read_csv(base/'choices_private.csv',dtype={'parents':str})
    groups=choices.groupby(['tile','sensor'])
    tasks=[(t,s,g.date.min()[:4],g.date.max()[:4]) for (t,s),g in groups]
    with ThreadPoolExecutor(4) as pool:
        stats=pd.concat(list(pool.map(lambda x:coverage(base,x),tasks)))
    joined=choices.merge(stats,on='scene',validate='one_to_one')
    assert len(joined)==len(choices),(len(joined),len(choices),stats.scene.iloc[0],choices.scene.iloc[0])
    seasonal=joined[joined.month.str[-2:].astype(int).between(5,10)]
    partial=seasonal[(seasonal.order==0)&(seasonal.footprint<90)]
    full=seasonal[(seasonal.footprint>=90)&(seasonal.cloud<=30)]
    extra=full.merge(partial[['tile','month']],on=['tile','month'])
    extra=extra.sort_values(['tile','month','order']).drop_duplicates(['tile','month'])
    print('Partial',len(partial),'additional',len(extra),flush=True)
    extra.to_csv(base/'extra_private.csv',index=False)
    for k,v in extra.groupby('tile'):print(k,len(v),flush=True)
    return extra


def fill(base,extra):
    table=pd.read_csv(base/'scenes_private.csv',dtype={'parents':str})
    publish(extra[['scene','date','tile','sensor','cloud','footprint']],'supplement')
    cache=assets(base)
    for row in labels(base).itertuples():
        c=row.cell
        with np.load(base/f'ndvi_{c}.npz') as z:
            v=z['v'];months=pd.Index(z['months'])
        add=extra[extra.parents.str.split('|',regex=False).map(lambda ids:str(c) in ids)]
        used=np.zeros_like(v,bool)
        if len(add):
            d=table[table.parents.str.split('|',regex=False).map(lambda ids:str(c) in ids)]
            route,_=geometry(c,d,cache)
            with ThreadPoolExecutor(3) as pool:
                for month,a,mask in pool.map(lambda rec:value(rec,cache,route),add.itertuples()):
                    j=months.get_loc(month)
                    h=np.isnan(v[j])&(a>0)
                    v[j,h]=a[h]
                    used[j,h]=True
        np.savez_compressed(base/f'enhanced_{c}.npz',v=v,filled=used,months=months.to_numpy(dtype='U7'))
        print(row.site,'extra pixel-months',used.sum(),flush=True)


if __name__=='__main__':
    base=Path(sys.argv[1])
    if '--fill' in sys.argv:fill(base,pd.read_csv(base/'extra_private.csv',dtype={'parents':str}))
    else:
        choose(base)
        acquire(base,'extra_private.csv')
