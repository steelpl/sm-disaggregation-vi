"""Apply the original three prior summer VV protocol wherever coverage permits."""
from census import Path, sys, np, pd, ThreadPoolExecutor, HERE
import json
sys.path.insert(0,str(HERE.parent/'s1_holdout'))
from satellite import read_year, choose, download


def targets(b):
    a = pd.read_csv(b/'pairs_private.csv')
    return a[a.year>=2018][['cell','site','year']].drop_duplicates().sort_values(['cell','year'])


def plan(rows,y):
    chosen = choose([v for v in rows if v['center']],y)
    out = []
    for v in chosen:
        neighbors = []
        if v['fraction']<.99:
            for u in rows:
                if (u['track']==v['track'] and u['direction']==v['direction']
                    and u['id'][:3]==v['id'][:3] and u['day']==v['day']):
                    dt = abs((pd.Timestamp(v['when'])-pd.Timestamp(u['when'])).total_seconds())
                    if 5<dt<=65:
                        neighbors.append(u['id'])
        out.append([v['id']]+sorted(neighbors))
    return out


def main(b):
    (b/'stac').mkdir(exist_ok=True)
    t = targets(b)
    keys = sorted({(s.cell,y) for s in t.itertuples() for y in range(s.year-3,s.year)})
    lookup = {}
    with ThreadPoolExecutor(7) as pool:
        for k,rows in zip(keys,pool.map(lambda k:read_year(b,*k),keys)):
            lookup[k] = rows
    tasks,windows = {},{}
    for s in t.itertuples():
        rows = [q for y in range(s.year-3,s.year) for q in lookup[s.cell,y]]
        objects = {v['id']:v for v in rows}
        links = plan(rows,s.year)
        windows[f'{s.cell}_{s.year}'] = links
        for group in links:
            for name in group:
                cells = tasks.setdefault(name,[objects[name],[]])[1]
                if s.cell not in cells:
                    cells.append(s.cell)
        print(s.site,s.year,len(links),len(tasks),flush=True)
    (b/'windows_private.json').write_text(json.dumps(windows))
    (b/'queue_private.json').write_text(json.dumps(list(tasks.values())))
    download(b,11)


if __name__=='__main__':
    main(Path(sys.argv[1]))
