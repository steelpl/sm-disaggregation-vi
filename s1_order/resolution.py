"""Spot-check the 320 m overview against an independent 160 m read of one scene per parent."""
import sys
from concurrent.futures import ThreadPoolExecutor
from scenes import Path, np, pd, json, targets, OUT
from radar import getrange,warp
from maps import power


def run(b,q,task):
    k,sites = task
    scene,cells = q[k]
    cache = b/'fine'/(k+'.npz')
    if not cache.exists():
        payload = getrange(scene['href'],0,8388607)
        try:
            a = np.stack([warp(payload,s.cell,3) for s in sites])
        except Exception:
            payload += getrange(scene['href'],len(payload),12582911)
            a = np.stack([warp(payload,s.cell,3) for s in sites])
        np.savez_compressed(cache,v=a,cells=[s.cell for s in sites])
    rows = []
    with np.load(cache) as z:
        for s in sites:
            ref = power(b,q[k],s.cell)
            f = 10*np.log10(z['v'][z['cells']==s.cell][0].astype(float))
            good = np.isfinite(ref+f)
            assert good.sum()>100
            rows.append(dict(site=s.site,group=s.role,year=s.year,common_pixels=good.sum(),
                             correlation=np.corrcoef(ref[good],f[good])[0,1],
                             db_rmse=np.sqrt(np.mean((ref[good]-f[good])**2))))
    return rows


def main(b):
    (b/'fine').mkdir(exist_ok=True)
    win = json.loads((b/'windows_private.json').read_text())
    q = {s['id']:(s,c) for s,c in json.loads((b/'queue_private.json').read_text())}
    tasks = {}
    for s in targets(b):
        ids = win[str(s.cell)][str(s.year)]
        mid = pd.Timestamp(f'{s.year-1}-07-15')
        chosen = min(ids,key=lambda k:abs(pd.Timestamp(q[k][0]['day'])-mid))
        tasks.setdefault(chosen,[]).append(s)
    rows = []
    with ThreadPoolExecutor(5) as pool:
        for batch in pool.map(lambda t:run(b,q,t),tasks.items()):
            rows.extend(batch)
            print(len(rows),'parents checked',flush=True)
    a = pd.DataFrame(rows)
    a.to_csv(OUT/'resolution.csv',index=False,float_format='%.9g')
    print(a[['correlation','db_rmse']].agg(['min','median','max']))


if __name__=='__main__':
    main(Path(sys.argv[1]))
