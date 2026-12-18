"""Read daily MSWEP and the same static fields as the transfer benchmark."""
from concurrent.futures import ThreadPoolExecutor
import sys,h5py
from inventory import Path,pd,np,DX,INVERSE
from catalog import extent
from screen import DAYS


def sources(base,resources,raw):
    table=pd.read_csv(base/'support_private.csv')
    path=resources/'SMAP_L4_SM_lmc_00000000T000000_Vv8011_001.h5'
    ix,jx=np.indices((36,36))
    for yr,t in table[table.role!='excluded'].groupby('year'):
        cells=t.cell.to_numpy()
        # The daily forcing always ends before the AM field. May is spin-up.
        days=pd.date_range(f'{yr-2}-12-01',f'{yr}-10-01')
        fields={}
        grids={}
        with h5py.File(path) as h:
            group=h['Land-Model-Constants_Data']
            for cell in cells:
                r,c=divmod(cell,1000)
                x,y=extent(cell)
                lon,lat=INVERSE.transform(x+(jx+.5)*DX/36,y-(ix+.5)*DX/36)
                row,col=((90-lat)*10).astype(int),((lon+180)*10).astype(int)
                grids[cell]=row,col
                fixed=[]
                for k in ('mwrtm_clay','mwrtm_sand','clsm_poros','clsm_wp','cell_elevation'):
                    ds=group[k]
                    z=ds[(r-1)*4:r*4,(c-1)*4:c*4].astype(float)
                    z[z==ds.attrs['_FillValue']]=np.nan
                    assert np.isfinite(z).any()
                    fixed.append(z[ix//9,jx//9].ravel())
                fields[cell]=np.stack(fixed,1)
                print(cell,'Missing constants',np.isnan(fields[cell]).any(1).sum(),flush=True)
        def visit(day):
            file=raw/(day.strftime('%Y%j')+'.nc')
            with h5py.File(file) as h:
                assert int(h['time'][0])==(day-pd.Timestamp('1900-01-01')).days
                assert h['precipitation'].attrs['units'] in (b'mm/d',b'mm/day',b'mm d-1')
                assert np.isclose(h['lat'][0],89.95) and np.isclose(h['lon'][0],-179.95)
                vals=[]
                for row,col in grids.values():
                    a,u=row.min(),col.min()
                    v=h['precipitation'][0,a:row.max()+1,u:col.max()+1]
                    assert np.isfinite(v).all() and v.min()>=0
                    vals.append(v[row-a,col-u].ravel())
            return np.stack(vals)
        with ThreadPoolExecutor(4) as pool:
            rain=np.stack(list(pool.map(visit,days-pd.Timedelta(days=1))))
        for j,cell in enumerate(cells):
            take=days>=f'{yr}-05-01'
            np.savez_compressed(base/f'forcing_{cell}.npz',rain=rain[take,j],fixed=fields[cell],ix=DAYS.get_indexer(days[take]))
            np.savez_compressed(base/f'rain_{cell}.npz',rain=rain[:,j],ix=DAYS.get_indexer(days))
        print('Completed',yr,len(cells),flush=True)


if __name__=='__main__':sources(*map(Path,sys.argv[1:4]))
