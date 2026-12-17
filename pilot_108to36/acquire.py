"""Acquire HLS for four artificial parent cells, reusing the 1 km pilot archive."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pilot'))
import fetch_hls as hls

BLOCKS = {'TX_W': (99, 213), 'TX_E': (99, 216),
          'ES_W': (67, 466), 'ES_E': (69, 469)}
# Query overlapping tiles in small groups to stay below the CMR page limit.
GROUPS = {
    'TX_MN': ('-99.15,30.45,-98.75,30.85', ['T14RMU','T14RMV','T14RNU','T14RNV']),
    'TX_L': ('-100.55,30.45,-100.25,30.85', ['T14RLU','T14RLV']),
    'ES_K': ('-5.20,40.40,-4.55,40.52', ['T30TUK']),
    'ES_LM': hls.AREAS['REMEDHUS'][2:],
}
OLD = {'TX':'TxSON', 'ES':'REMEDHUS'}


def locate(base, row, band):
    name = row[band].split('/')[-1]
    old = base.parent / 'pilot_1km' / OLD[row['region']] / 'hls' / name
    return old if old.exists() else base / 'hls' / name


def scenes(base):
    with (base / 'scenes.csv').open() as f:
        return list(csv.DictReader(f))


def catalog(base):
    if (base / 'scenes.csv').exists():
        return scenes(base)
    rows = []
    for key, (bbox, tiles) in GROUPS.items():
        hls.AREAS[key] = (2022, 2024, bbox, tiles)
        cache = base / (key + '.csv')
        old = base.parent / 'pilot_1km' / 'REMEDHUS' / 'scenes.csv'
        picks = hls.choose(key, old if key == 'ES_LM' and old.exists() else cache)
        print(key, len(picks), flush=True)
        rows.extend(dict(region=key[:2], **row) for row in picks)
    assert len({r['scene'] for r in rows}) == len(rows)
    assert {r['tile'] for r in rows} == {t for _, tiles in GROUPS.values() for t in tiles}
    with (base / 'scenes.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def main(base):
    (base / 'hls').mkdir(exist_ok=True, parents=True)
    rows = catalog(base)
    archive = Path(__file__).resolve().parent / 'results' / 'acquisitions.csv'
    if archive.exists():
        with archive.open() as f:
            expected = sorted(r['scene'] for r in csv.DictReader(f))
        if sorted(r['scene'] for r in rows) != expected:
            raise ValueError('CMR selection differs from archived acquisitions. Check before rerunning.')
    tasks = [(row[b], locate(base, row, b)) for row in rows for b in ('NDVI','Fmask')]
    missing = [url for url, path in tasks if not path.exists()]
    print('Total files', len(tasks), 'to download', len(missing), flush=True)
    errors = []
    with ThreadPoolExecutor(7) as pool:
        futures = {pool.submit(hls.retrieve, url, base / 'hls'): url.rsplit('/',1)[1]
                   for url in missing}
        for n, f in enumerate(as_completed(futures), 1):
            try:
                f.result()
            except Exception as exc:
                print('failed', futures[f], type(exc).__name__, flush=True)
                errors.append(futures[f])
            if n % 24 == 0:
                print('completed', n, '/', len(missing), flush=True)
    if errors:
        raise RuntimeError(f'{len(errors)} missing files. Re-run to resume.')
    assert all(p.exists() for _, p in tasks)
    print('Verified', len(tasks), 'files', flush=True)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
