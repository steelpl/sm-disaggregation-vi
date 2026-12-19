"""Shared definitions for the nested 4 x 4 EASE2 study."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
sys.path.insert(0, str(HERE.parent/'local_bias'))
from base import labels, source, extent, DX, INVERSE
from reconstruct import inputs, forward, tile, project

DAYS = pd.date_range('2020-01-01','2024-12-31')
FIT = pd.date_range('2021-01-01','2023-12-31')
SPIN = pd.date_range('2024-05-01','2024-09-30')
TEST = SPIN[31:]
CAL = pd.date_range('2023-06-01','2023-09-30')
assert len(TEST) == len(CAL) == 122
VI_DATES = pd.date_range('2021-01-01','2024-10-01',freq='MS')+pd.Timedelta(days=14)


def sites(b):
    df = labels(b).query("role != 'donor'").reset_index(drop=True)
    assert len(df) == 11 and (df.role == 'external').sum() == 9
    return df


def output(df, name):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(df).to_csv(OUT/(name+'.csv'),index=False,float_format='%.11g')


def center(x):
    return x-x.mean(axis=-1, keepdims=True)


def down(x):
    """1296 nominal 1 km areas, row-major, to 16 nominal 9 km areas."""
    return x.reshape(*x.shape[:-1],4,9,4,9).mean(axis=(-1,-3)).reshape(*x.shape[:-1],16)


def expand(x):
    return x[...,tile(np.arange(1296))]


def block(x):
    """Mean over the four children in each of four 18 km quadrants, on the 9 km grid."""
    z = x.reshape(*x.shape[:-1],2,2,2,2)
    return np.broadcast_to(z.mean(axis=(-1,-3),keepdims=True),z.shape).reshape(x.shape)


def index(c):
    return 4*(c//1000-1), 4*(c%1000-1)


def clock(c):
    return '073000' if c%1000 > 400 else '133000'
