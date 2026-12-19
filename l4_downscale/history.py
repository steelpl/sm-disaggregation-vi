"""Retrieve past NASA surface fields on the data host. Never request the 2024 test fields."""
from pathlib import Path
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'l4_recovery'))
from get_l4 import catalog, fetch


def main(b, workers=9):
    folder = b/'l4'
    folder.mkdir(exist_ok=True,parents=True)
    tasks = []
    for year in [2021,2022,2020,2019]:
        for url in catalog(folder,year):
            name = url.rsplit('/',1)[1]
            if not f'gph_{year}0' in name or int(name.split('_')[4][4:6])<6:
                continue
            if year<2021 and 'T133000' not in name:
                continue
            tasks.append((folder,url))
    assert len(tasks)==732
    todo = [t for t in tasks if not (folder/(t[1].split('/')[-1]+'.npy')).exists()]
    print('missing',len(todo),'of',len(tasks),flush=True)
    total = 0
    errors = []
    t0 = time.monotonic()
    with ProcessPoolExecutor(int(workers)) as pool:
        for j,job in enumerate(as_completed([pool.submit(fetch,t) for t in todo]),1):
            name,n = job.result()
            if n<0:
                errors.append(name)
            total += max(0,n)
            if j%25==0 or j==len(todo) or j==1:
                print(j,len(todo),name,round(total/1e6),'MB',round(time.monotonic()-t0),
                      's',len(errors),'failures',flush=True)
    if errors:
        raise RuntimeError('Retry missing assets')
    print('Past fields ready')


if __name__ == '__main__':
    main(Path(sys.argv[1]),*sys.argv[2:])
