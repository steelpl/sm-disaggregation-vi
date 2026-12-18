"""Cache the selected full-resolution NASA HLS-VI and matched QA assets on the analysis host."""
import sys,time
from concurrent.futures import ThreadPoolExecutor,as_completed
from base import pd,Path
from fetch_hls import retrieve


def folders(base):
    top=base.parent
    return [base/'hls',top/'pilot_1km'/'TxSON'/'hls',top/'pilot_1km'/'REMEDHUS'/'hls',
            top/'pilot_108to36'/'hls',top/'spatial_transfer'/'optical'/'hls']


def assets(base):
    return {p.name:p for folder in reversed(folders(base)) for p in folder.glob('*.tif')}


def main(base,manifest='scenes_private.csv'):
    (base/'hls').mkdir(exist_ok=True)
    table=pd.read_csv(base/manifest)
    cache=assets(base)
    urls=list(dict.fromkeys(u for row in table.itertuples() for u in [row.NDVI,row.Fmask]))
    need=[u for u in urls if u.rsplit('/',1)[1] not in cache]
    print('Needed',len(need),'reused',len(urls)-len(need),flush=True)
    start=time.monotonic()
    errors=[];size=0
    with ThreadPoolExecutor(8) as pool:
        jobs={pool.submit(retrieve,u,base/'hls'):u for u in need}
        for i,f in enumerate(as_completed(jobs),1):
            if f.exception() is not None:
                errors.append(jobs[f].split('/')[-1])
                print('failed',errors[-1],type(f.exception()).__name__,flush=True)
            else:size+=f.result()
            if i%20==0 or i==len(need):
                print(i,len(need),round(size/1e6,1),'MB',round(time.monotonic()-start,1),'s',len(errors),'errors',flush=True)
    if errors:raise RuntimeError('Retry acquisition for missing assets')


if __name__=='__main__':main(Path(sys.argv[1]),*sys.argv[2:])
