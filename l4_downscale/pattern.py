"""Past summer L4 contrasts only. Dates and valid land cells are checked before averaging."""
import sys
from shared import np,Path,center,calendar,index,clock,sample,write,TX


def extract(b):
    tab = sample(b)
    sources = {}
    for row in tab.itertuples():
        for yr in range(row.year-3,row.year):
            sources.setdefault((yr,clock(row.cell)),[]).append(row.cell)
    fields = {}
    manifest = []
    for (yr,hh),cells in sorted(sources.items()):
        folder = (b.parent/'l4_recovery' if yr==2023 else b)/'l4'
        filenames = sorted(folder.glob(f'SMAP_L4_SM_gph_{yr}0[6-9]??T{hh}_*.h5.npy'))
        dates = calendar(yr)[31:]
        assert len(filenames)==len(dates)==122,(yr,hh,len(filenames))
        maps = {c:np.empty((122,16)) for c in cells}
        for day,(date,path) in enumerate(zip(dates,filenames)):
            assert date.strftime('%Y%m%dT')+hh == path.name.split('_')[4]
            u = np.load(path)
            assert u.shape==(200,1360)
            for c in cells:
                r,s = index(c)
                assert 240<=r<=436 and 640<=s<=1996
                maps[c][day] = u[r-240:r-236,s-640:s-636].reshape(16)
            manifest.append(dict(date=str(date.date()),utc=hh,granule=path.name[:-4]))
        for c,z in maps.items():
            assert np.isfinite(z).all() and z.min()>=0 and z.max()<=1
            if yr==2023:
                np.testing.assert_array_equal(z,np.load(b.parent/'l4_recovery'/f'children_2023_{c}.npy')[31:])
            fields[yr,c] = center(z)
        print(yr,hh,len(cells),'complete parents',flush=True)
    assert len(manifest)==976
    write(manifest,'l4')
    stats = []
    for row in tab.itertuples():
        yr,c = row.year,row.cell
        years = np.arange(yr-3,yr)
        assert max(years)<yr and (yr==2022)==(c==TX)
        f = np.stack([fields[k,c] for k in years])
        avg = f.mean((0,1))
        assert f.shape==(3,122,16) and abs(avg.sum())<1e-12
        np.savez_compressed(b/f'past_{c}.npz',years=years,contrasts=f)
        stats.append(dict(site=row.site,year=yr,start=int(years[0]),end=int(years[-1]),
            dates=366,tiles=16,sd_3y=avg.std(),sd_1y=f[-1].mean(0).std(),
            interannual_rms=np.sqrt(np.mean((f.mean(1)-avg)**2)),
            corr_with_previous=np.corrcoef(avg,f[-1].mean(0))[0,1]))
    write(stats,'pattern')


if __name__=='__main__':
    extract(Path(sys.argv[1]))
