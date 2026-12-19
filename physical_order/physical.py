"""Project HAND and soil retention independently of ISMN values."""
from census import Path, sys, pd, np, DX, HERE, OUT
from hand import panels, tiles, corners
from pyproj import Transformer
from scipy.sparse import csr_matrix
from scipy.stats import rankdata
import rasterio as rio

sys.path.insert(0,str(HERE.parent/'simple_offsets'))
from predict import field, transform
from retention import NAME, check
PROJ = Transformer.from_crs(4326,6933,always_xy=True)
WIDTH = DX/36
GRID = np.arange(1296)
TILE = GRID//324*4+GRID%36//9


def weights(target,src):
    # Both sets of edges ascend. EPSG:6933 easting depends only on longitude,
    # northing only on latitude, so the rectangular area weights are separable.
    assert (np.diff(target)>0).all() and (np.diff(src)>0).all()
    overlap = np.minimum(target[1:,None],src[None,1:])-np.maximum(target[:-1,None],src[None,:-1])
    return csr_matrix(np.maximum(overlap,0)/WIDTH)


def heights(b,c):
    x,y = corners(c)
    amount = np.zeros((36,36))
    area = np.zeros_like(amount)
    for name,_ in tiles(c):
        path = b/'hand'/(name+'.npz')
        if not path.is_file():
            continue
        with np.load(path) as d:
            lon,lat,v = d['x'],d['y'],d['v'].astype(float)
        px = PROJ.transform(lon,np.zeros(len(lon)))[0]
        py = PROJ.transform(np.zeros(len(lat)),lat)[1]
        wx = weights(x+np.arange(37)*WIDTH,px)
        wy = weights(-y+np.arange(37)*WIDTH,-py)
        ok = np.isfinite(v)&(v>=0)&(v<10000)
        amount += (wy@np.where(ok,v,0.))@wx.T
        area += (wy@ok.astype(float))@wx.T
    assert np.max(area)<1.0001 and np.min(area)>=0
    return (amount/np.where(area>=.95,area,np.nan)).ravel(),area.ravel()


def ranks(v,mask):
    out = np.full(len(v),np.nan)
    if mask.any():
        out[mask] = (rankdata(v[mask])-.5)/mask.sum()
    return out


def export(b,s,h,soil,area):
    both = np.isfinite(h+soil)
    hr = ranks(-h,both)
    sr = ranks(soil,both)
    index = (hr+sr)/2
    local = np.full(len(index),np.nan)
    for tile in range(16):
        keep = both&(TILE==tile)
        local[keep] = 100*ranks(index,keep)[keep]
    base = b/'maps'/str(s.cell)
    np.savez_compressed(base.with_suffix('.npz'),hand=-h,soil=soil,joint=index,
                        hand_rank=hr,soil_rank=sr,area=area,percentile=local)
    with rio.open(base.with_suffix('.tif'),'w',driver='GTiff',width=36,height=36,count=4,
                  crs='EPSG:6933',transform=transform(s.cell),nodata=-9999.,dtype='float32',
                  compress='deflate',predictor=3) as ds:
        for i,v in enumerate([h,soil,index,local],1):
            ds.write(np.where(np.isfinite(v),v,-9999.).reshape(36,36).astype('f4'),i)
        ds.descriptions = ('Mean HAND (m), lower predicts wetter',
                           'SoilGrids 0 to 5 cm retention at 33 kPa (m3/m3)',
                           'Equal mean of two wetness percentiles in the parent (0 to 1)',
                           'Combined wetness percentile in the 9 km tile (0 to 100)')
        ds.update_tags(source='ASF GLO-30 HAND v1 2021 and ISRIC SoilGrids wv0033',
                       use='Static spatial ranking. No volumetric downscaling.')
    return dict(site=s.site,panel='new' if s.site.startswith('P') else 'prior_US',
                hand_pixels=np.isfinite(h).sum(),soil_pixels=np.isfinite(soil).sum(),
                common_pixels=both.sum(),min_hand_area=area.min())


def main(b):
    (b/'maps').mkdir(exist_ok=True)
    records = []
    with rio.open(check(b.parent/'simple_offsets'/NAME)) as src:
        assert src.tags()['Mapped_units']=='10-3cm3cm-3'
        for s in panels(b).itertuples():
            h,area = heights(b,s.cell)
            v,mask = field(src,s.cell)
            soil = np.where(mask,v,np.nan)
            if s.site.startswith('H'):
                with np.load(b.parent/'s1_holdout'/'maps'/f'{s.cell}_2025.npz') as old:
                    np.testing.assert_allclose(soil,old['soil'],atol=1.e-10)
            records.append(export(b,s,h,soil,area))
            if len(records)%10==0:
                print('Mapped parents',len(records),flush=True)
    d = pd.DataFrame(records)
    d.to_csv(OUT/'coverage.csv',index=False,float_format='%.7g')
    print(d.groupby('panel')[['hand_pixels','soil_pixels','common_pixels']].sum().to_string())


if __name__=='__main__':
    main(Path(sys.argv[1]))
