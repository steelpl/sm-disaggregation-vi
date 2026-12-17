"""Reuse the original half-month HLS-VI sampling procedure for new blocks."""
import csv
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import sys
from sites import NEW, OUT
import fetch_hls

def download(base, early=False):
    root = base/'optical'
    root.mkdir(parents=True,exist_ok=True)
    (root/'hls').mkdir(exist_ok=True)
    manifest = OUT/('early_acquisitions.csv' if early else 'acquisitions.csv')
    allrows = []
    with ThreadPoolExecutor(3 if early else 8) as pool:
        for name, (_,_,bbox,tiles) in NEW.items():
            if early and name!='SA':
                continue
            if early:
                name='SA21'
            fetch_hls.AREAS[name] = (2021,2021,bbox,tiles) if early else (2023,2024,bbox,tiles)
            rows = fetch_hls.choose(name,root/(name+'.csv'))
            assert len(rows) == len(set(r['scene'] for r in rows))
            allrows.extend(dict(block=name, **{k:r[k] for k in ['scene','date','cloud']}) for r in rows)
            if manifest.exists():
                with manifest.open() as f:
                    ids = {r['scene'] for r in csv.DictReader(f) if r['block']==name}
                assert ids=={r['scene'] for r in rows}
            tasks = [pool.submit(fetch_hls.retrieve,r[k],root/'hls')
                     for r in rows for k in ['NDVI','Fmask']]
            failures = 0
            for i, task in enumerate(as_completed(tasks),1):
                try:
                    task.result()
                except Exception as exc:
                    print(type(exc).__name__,flush=True)
                    failures += 1
                if i%24==0:
                    print(name,i,len(tasks),flush=True)
            if failures:
                print('Rerun to retry',failures,name,flush=True)
            else:
                (root/(name+'.ready')).write_text(str(len(rows)))
    assert all((root/(k+'.ready')).exists() for k in (['SA21'] if early else NEW))
    OUT.mkdir(exist_ok=True)
    with manifest.open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(allrows[0]))
        w.writeheader()
        w.writerows(allrows)
    print('Verified',len(allrows),'scenes',flush=True)

if __name__=='__main__':
    download(Path(sys.argv[1]), '--early' in sys.argv)
