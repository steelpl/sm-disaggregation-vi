"""Independent test locations. No target outcomes were used to rank sites."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / 'results'
sys.path.insert(0, str(HERE.parent / 'pilot_108to36'))
sys.path.insert(0, str(HERE.parent / 'pilot'))

# Upper-left EASE2 row and column (one-based), CMR query, two complete HLS tiles.
NEW = {
    'NA': (82,218,'-98.4900,36.0172,-98.3100,36.1972',['T14SNF','T14SNE']),
    'EU': (56,536,'20.3158,45.9260,20.4958,46.1060',['T34TDS','T34TDR']),
    'SA': (288,330,'-57.0504,-24.9911,-56.8704,-24.8111',['T21JWN','T21JVN']),
    'AF': (288,568,'31.9595,-24.9881,32.1395,-24.8081',['T36JVT','T36JUT']),
    'AU': (288,873,'145.9595,-24.9881,146.1395,-24.8081',['T55JDN','T55JCN']),
}
OLD = {'TX_W': (99,213), 'TX_E': (99,216), 'ES_W': (67,466), 'ES_E': (69,469)}
SITES = {**OLD, **{k:v[:2] for k,v in NEW.items()}}
