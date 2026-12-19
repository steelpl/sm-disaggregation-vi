"""Independently parse the original hourly records and verify every stored daily mean."""
from functools import lru_cache
from datetime import datetime, timedelta
from observations import Path, sys, np, pd, os, ThreadPoolExecutor, DX, OUT, YEARS, INVERSE


@lru_cache(None)
def make_dates(hour,south):
    dates = {}
    for l,y in enumerate(YEARS):
        day = datetime(int(y),12 if south else 6,1)
        end = datetime(int(y)+1,4,1) if south else datetime(int(y),10,1)
        j = 0
        while day<end:
            if day.month!=2 or day.day!=29:
                dt = day+timedelta(hours=hour)
                dates[dt.strftime('%Y/%m/%d %H:%M').encode()] = (l,j)
                j += 1
            day += timedelta(days=1)
    return dates,j


def read(t):
    lon,lat = INVERSE.transform((t.cell%1000-482.5)*DX,(203.5-t.cell//1000)*DX)
    hour = round(6-lon/15)
    dt,n = make_dates(hour,lat<0)
    flag = f'{hour%24:02}:00'.encode()
    total = np.zeros((len(YEARS),n))
    count = np.zeros_like(total)
    with (Path(os.environ['ISMN_ROOT'])/t.path).open('rb') as f:
        for line in f:
            if line[11:16]!=flag:
                continue
            ij = dt.get(line[:16])
            if ij is not None:
                tok = line.split()
                if tok[13]==b'G' and 0<=float(tok[12])<=1:
                    total[ij] += float(tok[12])
                    count[ij] += 1
    return t.Index,(total/np.where(count>0,count,np.nan)).ravel()


def main(b):
    files = pd.read_csv(b/'files_private.csv',dtype={'station':str})
    with ThreadPoolExecutor(6) as pool:
        records = {}
        for i,(key,z) in enumerate(pool.map(read,files.itertuples()),1):
            records[key] = z
            if i%100==0:
                print('Reparsed',i,flush=True)
    width = max(map(len,records.values()))
    x = pd.DataFrame(np.stack([np.pad(records[i],(0,width-len(records[i])),constant_values=np.nan)
                               for i in files.index]))
    assert np.array_equal(x.index,files.index)
    x.index = pd.MultiIndex.from_frame(files[['point','station']])
    groups = x.groupby(level=[0,1]).mean().groupby(level=0).mean()
    q = pd.read_csv(b/'main_private.csv')
    total = 0
    diff = 0.
    grouped = files.drop_duplicates('point').set_index('point')
    for (net,c),t in files.groupby(['network','cell']):
        with np.load(b/'parents'/f'{net}_{c}.npz') as z:
            a,p = z['v'],z['points']
            step = a.shape[-1]
            ref = groups.loc[p].to_numpy()[:,:len(YEARS)*step].reshape(a.shape)
            np.testing.assert_allclose(ref,a,atol=1.e-12,rtol=0)
            total += np.isfinite(ref).sum()
    calendars = {}
    for t in q.itertuples():
        name = b/'means'/f'{t.key}_{t.year}.npz'
        lon,lat = INVERSE.transform((t.cell%1000-482.5)*DX,(203.5-t.cell//1000)*DX)
        dt,n = make_dates(round(6-lon/15),lat<0)
        if t.cell not in calendars:
            calendars[t.cell] = np.empty((len(YEARS),n),dtype='datetime64[h]')
            for stamp,(yr,day) in dt.items():
                calendars[t.cell][yr,day] = datetime.strptime(stamp.decode(),'%Y/%m/%d %H:%M')
        calendar = calendars[t.cell]
        with np.load(name) as z:
            ids = [z[k] for k in ['left_a','left_b','right_a','right_b']]
            assert all(len(i)>0 for i in ids)
            assert len(set(np.concatenate(ids)))==sum(map(len,ids))==t.n1+t.n2
            assert len(grouped.loc[np.concatenate(ids)].drop_duplicates(['lat','lon']))==t.n1+t.n2
            y = t.year-2015
            np.testing.assert_array_equal(z['dates'],calendar[y-1:y+1,z['days']])
            for k,pp in enumerate(ids):
                v = groups.loc[pp].to_numpy()[:,:len(YEARS)*n].reshape(len(pp),len(YEARS),n)
                v = v[:,y-1:y+1][:,:,z['days']]
                assert np.isfinite(v).all()
                error = np.max(np.abs(v.mean(0)-z['means'][k//2,k%2]))
                diff = max(diff,error)
                assert error<1.e-12
    out = dict(files=len(files),locations=len(groups),valid_location_mornings=total,
               verified_windows=len(q),verified_group_means=8*q.days.sum(),max_abs_error=diff)
    pd.DataFrame([out]).to_csv(OUT/'raw_checks.csv',index=False,float_format='%.7g')
    print(out)


if __name__=='__main__':
    main(Path(sys.argv[1]))
