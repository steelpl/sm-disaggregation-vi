"""Use only record availability to select adjacent summers and ISMN pairs."""
from census import Path, os, sys, np, pd, OUT, INVERSE, DX, ThreadPoolExecutor
from itertools import combinations

YEARS = np.arange(2015,2026)
DAYS = 122


def offset(c):
    lon,_ = INVERSE.transform((c%1000-482.5)*DX,(203.5-c//1000)*DX)
    return int(np.rint(-lon/15))


def times(c):
    return pd.DatetimeIndex(np.concatenate([pd.date_range(f'{y}-06-01',periods=DAYS*24,freq='h').values
                                           for y in YEARS]))+pd.Timedelta(hours=offset(c))


def mean(x):
    n = np.isfinite(x).sum(0)
    return np.nansum(x,axis=0)/np.where(n>0,n,np.nan)


def read(b,row):
    name = b/'hours'/f'{row.Index}.npz'
    if name.exists():
        with np.load(name) as f:
            assert str(f['path'])==row.path
        return
    x = pd.read_csv(Path(os.environ['ISMN_ROOT'])/row.path,sep=r'\s+',header=None,
                    usecols=[0,1,12,13],dtype=str,encoding_errors='replace')
    sm = pd.to_numeric(x[12],errors='coerce')
    good = sm.between(0,1)&(x[13]=='G')
    t = pd.to_datetime(x.loc[good,0]+' '+x.loc[good,1],format='%Y/%m/%d %H:%M')
    series = pd.Series(sm[good].to_numpy(float),index=t).groupby(level=0).mean()
    v = series.reindex(times(row.cell)).to_numpy().reshape(len(YEARS),DAYS,24)
    np.savez_compressed(name,path=row.path,values=v)


def main(b):
    d = pd.read_csv(b/'candidates_private.csv',dtype={'station':str})
    d = d[d.five&(d.lat>=0)]
    d = d[d.groupby(['cell','network']).pixel.transform('nunique')>=2]
    (b/'hours').mkdir(exist_ok=True)
    (b/'truth').mkdir(exist_ok=True)
    print('5 cm files',len(d),flush=True)
    with ThreadPoolExecutor(7) as pool:
        for i,_ in enumerate(pool.map(lambda v:read(b,v),d.itertuples()),1):
            if i%100==0:
                print(i,flush=True)
    rows = []
    for (c,net),g in d.groupby(['cell','network']):
        pix,values,old = [],[],[]
        for p,group in g.groupby('pixel'):
            st = []
            for _,s in group.groupby('station'):
                a = []
                for j in s.index:
                    with np.load(b/'hours'/f'{j}.npz') as f:
                        a.append(f['values'])
                st.append(mean(np.stack(a)))
            pix.append(p)
            values.append(mean(np.stack(st)))
            old.append(group.other_inventory.any())
        v = np.stack(values,axis=2)
        np.savez_compressed(b/'truth'/f'{net}_{c}.npz',pix=pix,values=v)
        observed = np.isfinite(v[:,:,:,6])
        for i,j in combinations(range(len(pix)),2):
            common = observed[:,:,i]&observed[:,:,j]
            n = common.sum(1)
            overlap = (common[1:]&common[:-1]).sum(1)
            use = np.where((n[1:]>=60)&(n[:-1]>=60)&(overlap>=30))[0]+1
            if len(use)==0:
                continue
            def tile(p):
                return p//324*4+p%36//9
            k = use[-1]
            rows.append(dict(cell=c,network=net,i=pix[i],j=pix[j],local=tile(pix[i])==tile(pix[j]),
                             fresh=not (old[i] or old[j]),year=YEARS[k],n0=n[k-1],n1=n[k],
                             overlap=overlap[k-1],seasons=len(use)))
    a = pd.DataFrame(rows)
    ids = {c:f'P{i+1:03d}' for i,c in enumerate(sorted(a.cell.unique()))}
    a['site'] = a.cell.map(ids)
    a.to_csv(b/'pairs_private.csv',index=False)
    a[['cell','site']].drop_duplicates().to_csv(b/'sites_private.csv',index=False)
    print(a.groupby('network').agg(pairs=('cell','size'),local=('local','sum'),
          fresh=('fresh','sum'),cells=('cell','nunique'),first=('year','min'),last=('year','max')).to_string())
    print(a.groupby(['local','fresh']).agg(n=('cell','size'),parents=('cell','nunique'),
          nnet=('network','nunique')).to_string(),flush=True)


if __name__=='__main__':
    main(Path(sys.argv[1]))
