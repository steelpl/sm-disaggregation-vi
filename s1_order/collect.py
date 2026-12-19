"""Cache 1 km VV from range reads of Sentinel-1 RTC cloud-optimized GeoTIFFs."""
import sys
import time
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from scenes import Path, np
from radar import fetch


def cached(p, cells):
    if not p.exists():
        return False
    with np.load(p) as z:
        return np.isin(cells,z['cells']).all()


def path(b,scene,cells):
    name = scene['id']+'.npz'
    older = b.parent/'independent_recovery'/'vv'/name
    if cached(older,cells):
        return older
    return b/'vv'/name


def run(b,pair):
    scene,cells = pair
    p = path(b,scene,cells)
    if cached(p,cells):
        return 0
    fetch(b,scene,cells)
    with np.load(p) as z:
        return int(z['nbytes'])


def main(b,workers):
    (b/'vv').mkdir(exist_ok=True)
    tasks = json.loads((b/'queue_private.json').read_text())
    # Process each scene once, even if it contributes to several parents.
    start = time.monotonic()
    failed = []
    size = 0
    print('scenes',len(tasks),flush=True)
    with ThreadPoolExecutor(workers) as pool:
        jobs = {pool.submit(run,b,v):v[0]['id'] for v in tasks}
        for i,job in enumerate(as_completed(jobs),1):
            if job.exception():
                failed.append(jobs[job])
                print('failed',jobs[job],type(job.exception()).__name__,flush=True)
            else:
                size += job.result()
            if i%20==0 or i in [1,5,10,len(tasks)]:
                print(i,'of',len(tasks),'failed',len(failed),'MB',size//1000000,
                      'seconds',round(time.monotonic()-start),flush=True)
    if failed:
        raise RuntimeError('Run collect again to retry incomplete scenes.')


if __name__=='__main__':
    main(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 10)
