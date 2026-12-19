"""Define the holdout using geometry, dates and record availability only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import sys, os, re
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0,str(HERE.parent/'independent_recovery'))
from inventory import location, DX, INVERSE
DAYS = pd.date_range('2025-06-01','2025-09-30')
YEARS = [2022,2023,2024,2025]


def inventory(b):
    raw = Path(os.environ['ISMN_ROOT'])
    path = b/'inventory_private.csv'
    if path.exists():
        return pd.read_csv(path,dtype={'station':str})
    d = pd.read_csv(b.parent/'independent_recovery'/'inventory_private.csv',dtype={'station':str})
    prior = set(d.path)
    # Include stations whose record began in 2025, beyond the previous index.
    def scan(net):
        extra = []
        for f in (raw/net).glob('*/*_sm_*.stm'):
            rel = str(f.relative_to(raw))
            if rel in prior:
                continue
            m = re.search(r'_sm_([0-9.]+)_([0-9.]+)_',f.name)
            if m is None or not (.049<=float(m[2])<=.051 and float(m[1])<=.051):
                continue
            if f.stem.split('_')[-1]<'20220101':
                continue
            with f.open('rb') as fh:
                a = fh.readline().split()
                if len(a)<15:
                    continue
                fh.seek(max(0,f.stat().st_size-4096))
                z = fh.read().strip().splitlines()[-1].split()
            lat,lon = map(float,a[7:9])
            if not (24<=lat<=49.5 and -126<=lon<=-66):
                continue
            cell,pixel,tile = location(lon,lat)
            extra.append(dict(network=net,station=f.parent.name,path=rel,cell=cell,pixel=pixel,tile=tile,
                              top=float(a[10]),bottom=float(a[11]),lat=lat,lon=lon,
                              start=a[0].decode(),end=z[0].decode()))
        return extra
    nets = sorted(d[d.lon.between(-126,-66)&d.lat.between(24,49.5)].network.unique())
    with ThreadPoolExecutor(5) as pool:
        extra = [w for batch in pool.map(scan,nets) for w in batch]
    print('additional records',len(extra),flush=True)
    if extra:
        d = pd.concat([d,pd.DataFrame(extra)],ignore_index=True)
    prior_cells = pd.read_csv(b.parent/'simple_offsets'/'panel_private.csv')
    assert len(prior_cells)==53
    old = d[d.cell.isin(prior_cells.cell)]
    used = set(zip(old.network,old.station))
    d = d[(~d.cell.isin(prior_cells.cell)) & d.lon.between(-126,-66)&d.lat.between(24,49.5)
          & d.bottom.between(.049,.051)&(d.top<=.051)&(d.end>='2022/06/')&(d.start<'2025/10/')]
    d = d[[k not in used for k in zip(d.network,d.station)]]
    d = d[d.groupby(['network','cell']).pixel.transform('nunique')>=2].copy()
    caches = [b.parent/'brf36',b.parent/'independent_recovery'/'subset']
    seen = set()
    for p in caches:
        x = pd.read_csv(p/'inventory_private.csv',dtype={'station':str})
        seen.update(zip(x.network,x.station))
    d['in_old_inventory'] = [k in seen for k in zip(d.network,d.station)]
    d = d.sort_values(['network','cell','station','path']).reset_index(drop=True)
    d.to_csv(path,index=False)
    return d


def get_hour(c):
    # Nearest UTC hour to 06:00 local mean solar time at the 36 km parent centre.
    lon,_ = INVERSE.transform((c%1000-482.5)*DX,(203.5-c//1000)*DX)
    return int(np.rint(6-lon/15))


def scans(b,d):
    raw = Path(os.environ['ISMN_ROOT'])
    (b/'hours').mkdir(exist_ok=True)
    def read(row):
        dest = b/'hours'/f'{row.Index:05d}.npz'
        if dest.exists():
            with np.load(dest) as f:
                assert str(f['path'])==row.path
            return
        x = pd.read_csv(raw/row.path,sep=r'\s+',header=None,usecols=[0,1,12,13],
                        dtype={0:str,1:str,13:str},encoding_errors='replace')
        x = x.loc[x[0].str[5:7].isin(['06','07','08','09']) & x[0].str[:4].isin(list(map(str,YEARS)))
                  & (x[13]=='G')]
        v = pd.to_numeric(x[12],errors='coerce')
        t = pd.to_datetime(x[0]+' '+x[1],format='%Y/%m/%d %H:%M')
        assert t.is_unique
        ok = v.between(0,1)
        series = pd.Series(v[ok].to_numpy(),index=t[ok])
        hours = [pd.date_range(f'{year}-06-01',periods=122*24,freq='h') for year in YEARS]
        values = np.stack([series.reindex(h).to_numpy(dtype=float).reshape(122,24) for h in hours])
        np.savez_compressed(dest,values=values,path=row.path)
    with ThreadPoolExecutor(6) as pool:
        for j,_ in enumerate(pool.map(read,d.itertuples()),1):
            if j%50==0:
                print(j,len(d),flush=True)


def mean(x):
    n = np.isfinite(x).sum(0)
    return np.nansum(x,0)/np.where(n>0,n,np.nan)


def main(b):
    b.mkdir(parents=True,exist_ok=True)
    OUT.mkdir(exist_ok=True)
    d = inventory(b)
    print('candidate files',len(d),flush=True)
    scans(b,d)
    rows,metadata = [],[]
    (b/'truth').mkdir(exist_ok=True)
    for (net,c),g in d.groupby(['network','cell']):
        hour = get_hour(c)
        pix = np.sort(g.pixel.unique())
        fields = []
        for p in pix:
            st = []
            for _,x in g[g.pixel==p].groupby('station'):
                data = []
                for j in x.index:
                    with np.load(b/'hours'/f'{j:05d}.npz') as f:
                        data.append(f['values'])
                st.append(mean(np.stack(data)))
            fields.append(mean(np.stack(st)))
        val = np.stack(fields,axis=2)
        valid = np.isfinite(val[:,:,:,hour])
        for i,j in combinations(range(len(pix)),2):
            z = valid[:,:,i]&valid[:,:,j]
            tile = pix//324*4+(pix%36)//9
            rows.append(dict(cell=c,network=net,i=pix[i],j=pix[j],local=tile[i]==tile[j],
                             overlap=int((z[-2]&z[-1]).sum()),**{'d'+str(y):int(z[q].sum())
                             for q,y in enumerate(YEARS)}))
        np.savez_compressed(b/'truth'/f'{net}_{c}.npz',pix=pix,val=val,hour=hour)
        metadata.append(dict(cell=c,network=net,pixels=len(pix),hour=hour,stations=g.station.nunique(),
                             previous_inventory=g.in_old_inventory.any()))
    a = pd.DataFrame(rows)
    a.to_csv(b/'support_private.csv',index=False)
    head = pd.DataFrame(metadata)
    keep = a[(a.d2025>=60)|(a.d2024>=60)]
    sel = head.merge(keep[['network','cell']].drop_duplicates())
    # Distinct networks can share a parent. Only pair within networks and resample by parent.
    codes = {c:f'H{j+1:02d}' for j,c in enumerate(sorted(sel.cell.unique()))}
    sel['site'] = sel.cell.map(codes)
    assert not sel.duplicated(['site','network']).any()
    sel.to_csv(b/'sites_private.csv',index=False)
    print('active parents',sel.cell.nunique())
    print(keep.groupby('network').agg(parents=('cell','nunique'),pairs=('i','size'),local=('local','sum')))
    for col in ['d2022','d2023','d2024','d2025']:
        g = a[(a[col]>=60)&a.local]
        print(col,len(g),g.cell.nunique(),g.network.value_counts().to_dict())


if __name__=='__main__':
    main(Path(sys.argv[1]))
