"""Retrieve the single ISRIC 1 km layer. Verify before any prediction."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import sys
import time
import requests

NAME = 'wv0033_0-5cm_mean_1000.tif'
URL = 'https://files.isric.org/soilgrids/latest/data_aggregated/1000m/wv0033/' + NAME
SHA = '75da237e1e819cc8c47ba68d5d02563d1187988e943c2d0c04db171616c9cbc1'
SIZE = 173530050
STEP = 2**20


def check(p):
    with p.open('rb') as f:
        digest = hashlib.file_digest(f, 'sha256').hexdigest()
    if digest != SHA:
        raise ValueError(f'ISRIC checksum mismatch {digest}')
    return p


def download(b):
    b.mkdir(exist_ok=True, parents=True)
    p = b / NAME
    if p.exists():
        return check(p)
    parts = b / 'segments'
    parts.mkdir(exist_ok=True)

    def get(i):
        j = min(i+STEP, SIZE)-1
        out = parts / f'{i:09d}.bin'
        if out.exists() and out.stat().st_size == j-i+1:
            return out
        for k in range(5):
            try:
                r = requests.get(URL, headers={'Range': f'bytes={i}-{j}'}, timeout=80)
                r.raise_for_status()
                assert r.headers['Content-Range'] == f'bytes {i}-{j}/{SIZE}'
                assert len(r.content) == j-i+1
                out.write_bytes(r.content)
                return out
            except Exception:
                if k == 4:
                    raise
                time.sleep(2**k)

    tmp = p.with_suffix('.tmp')
    with tmp.open('wb') as f, ThreadPoolExecutor(4) as pool:
        for n, piece in enumerate(pool.map(get, range(0, SIZE, STEP))):
            f.write(piece.read_bytes())
            if n % 10 == 0:
                print(n+1, 'MiB assembled', flush=True)
    check(tmp)
    tmp.replace(p)
    for i in range(0, SIZE, STEP):
        (parts / f'{i:09d}.bin').unlink(missing_ok=True)
    return p


if __name__ == '__main__':
    print(download(Path(sys.argv[1])), 'SHA256 OK')
