"""Pick one low-cloud HLS-VI scene per month and 100 km tile from the three preceding years."""
import sys,time,datetime as dt
from concurrent.futures import ThreadPoolExecutor
from base import Path,Transformer,pd,np,labels,years,zone,coords
import requests
from fetch_hls import CMR


def tiles(c):
    u,v=coords(c)
    candidates={}
    for i in range(int(u.min()//1e5)-1,int(u.max()//1e5)+1):
        for j in range(int(v.min()//1e5),int(v.max()//1e5)+2):
            dx=u-i*1.e5
            dy=(j+1)*1.e5-v
            margin=np.minimum.reduce([dx,109800-dx,dy,109800-dy])
            if (margin>1150).any():
                candidates[(zone(c),i,j)]=margin
    left=np.ones(u.shape,bool)
    used=[]
    while left.any():
        k=max(candidates,key=lambda t:(((candidates[t]>1150)&left).sum(),candidates[t].mean()))
        m=candidates.pop(k)
        assert (left&(m>1150)).any()
        left&=m<=1150
        used.append(k)
    return used


def query(base,task):
    (z,i,j),yr,sensor=task
    cache=base/'cmr'/f'{z}_{i}_{j}_{yr[-1]}_{sensor}.csv'
    if cache.exists():return pd.read_csv(cache).to_dict('records')
    proj=Transformer.from_crs(32600+z,4326,always_xy=True)
    lon,lat=proj.transform((i+.5)*1.e5,(j+.5)*1.e5)
    params=dict(short_name=f'HLS{sensor}_VI',version='2.0',point=f'{lon:.6f},{lat:.6f}',
        temporal=f'{yr[0]}-01-01T00:00:00Z,{yr[-1]}-12-31T23:59:59Z',page_size=2000)
    for step in range(5):
        try:
            a=requests.get(CMR,params=params,timeout=70)
            a.raise_for_status()
            raw=a.json()['feed']['entry']
            assert 0<len(raw)==int(a.headers['CMR-Hits'])
            break
        except (requests.RequestException,ValueError,AssertionError):
            if step==4:raise
            time.sleep(2**step)
    out=[]
    for e in raw:
        name=e['title']
        tile,stamp=name.split('.')[2:4]
        if int(tile[1:3])!=z:continue
        date=dt.datetime.strptime(stamp[:7],'%Y%j').date()
        if date.year not in yr:continue
        links=[a['href'] for a in e['links'] if a['href'].startswith('https://data.lpdaac.earthdatacloud.nasa.gov/')]
        bands={k:next(u for u in links if u.endswith('.'+k+'.tif')) for k in ['NDVI','Fmask']}
        out.append(dict(tile=tile,scene=name,date=str(date),sensor=sensor,cloud=float(e.get('cloud_cover') or 100),**bands))
    assert out and len(set(row['tile'] for row in out))==1,(z,i,j,sensor,len(out),set(row['tile'] for row in out))
    pd.DataFrame(out).to_csv(cache,index=False)
    print(cache.stem,out[0]['tile'],len(out),flush=True)
    return out


def main(base):
    (base/'cmr').mkdir(exist_ok=True,parents=True)
    tasks={}
    for c in labels(base).cell:
        for k in tiles(c):
            for sensor in ['S30','L30']:
                tasks.setdefault((k,tuple(years(c)),sensor),[]).append(c)
    print('queries',len(tasks),flush=True)
    with ThreadPoolExecutor(5) as pool:
        chunks=[]
        for task,rows in zip(tasks,pool.map(lambda t:query(base,t),tasks)):
            d=pd.DataFrame(rows)
            d['parents']='|'.join(map(str,tasks[task]))
            chunks.append(d)
    table=pd.concat(chunks,ignore_index=True)
    assert table.scene.is_unique
    table['month']=table.date.str[:7]
    table['distance']=(table.date.str[-2:].astype(int)-15).abs()
    table=table.sort_values(['tile','month','cloud','distance','scene'])
    table['order']=table.groupby(['tile','month']).cumcount()
    table.to_csv(base/'choices_private.csv',index=False)
    chosen=table[table.order==0]
    print(chosen.groupby('tile').size().to_string(),flush=True)
    chosen.to_csv(base/'scenes_private.csv',index=False)
    print('Selected',len(chosen),'scenes',flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
