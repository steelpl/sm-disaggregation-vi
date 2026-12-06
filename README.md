# sm-disaggregation-vi

Spatial disaggregation of coarse (0.25 deg) satellite soil moisture to 0.05 deg
and 0.01 deg using MODIS NDVI. The method relates an exponentially weighted
k-day mean of soil moisture to vegetation index changes. This is the code
behind the 2016-2017 IEEE study (Seokhyeon Kim, UNSW). The repository holds:

* `legacy/`: an exact snapshot of the original analysis folder (MATLAB R2016a,
  345 files), kept for provenance;
* `src/+smd/`: an optimised, documented re-implementation of the final
  pipelines (`USA_NEW` station mode, `REMEDHUS` grid mode);
* `tests/`: equivalence tests against verbatim copies of the legacy kernels,
  and a benchmark.

Private repository. Data files (`*.mat`, `*.tif`) are not versioned.

## Quick start

```matlab
cd sm-disaggregation-vi
setup_paths
cd <folder with the legacy inputs>      % SM_COA_daily.mat, OBSTIME_COA_daily.mat, ...
run_usa_pipeline                       % or run_remedhus_pipeline
```

Edit the settings block at the top of the driver scripts. All defaults are in
`smd.config`. Outputs keep the legacy folder, file and variable names, so the
legacy evaluation and plotting scripts (`b1`-`b5`) can read them unchanged.

Requirements: MATLAB R2020a or later with the Statistics and Machine Learning,
Image Processing, Global Optimization and Mapping toolboxes. Parallel Computing
Toolbox is optional. The VI step uses
[`smoothn.m`](https://www.mathworks.com/matlabcentral/fileexchange/25634) (Garcia, 2010),
included unmodified in `external/` (see `external/README.md`).

## What was optimised

| Kernel | Legacy (s) | Optimised (s) | Speed-up |
|--------|-----------:|--------------:|---------:|
| GA cost evaluation (weighted mean + R^2, k = 100) | 0.183 | 0.000098 | ~1,900x |
| GA parameter fit, one cell (~11,900 evaluations)* | ~2,175 | 3.7 | ~590x |
| Disaggregation, one 0.05-deg cell (5x5), 730 days, k = 100 | 4.95 | 0.18 | 27x |
| Disaggregation, one 0.01-deg cell (25x25), 730 days, k = 100 | 85.3 | 0.35 | 243x |
| MODIS QA decoding, 0.01-deg CONUS raster | 2.39 | 0.019 | 125x |

MATLAB R2025b, 6-core Windows PC, synthetic data (`tests/bench_speed.m`).
*Legacy fit time = number of evaluations x legacy cost time. The legacy code ran
GA with `UseParallel`, so its wall time was lower by up to the number of workers.

Main changes:

* **Weighted mean** (`smd.weighted_avg`): two FIR filters replace the per-day loop
  that rebuilt the weight vector element by element. This is the inner loop of
  every GA evaluation.
* **Disaggregation** (`smd.disaggregate_cell`): array operations over the
  `[n x n x k]` window replace the per-pixel double loop; weights are computed
  once per cell.
* **I/O**: `SM_COA_daily.mat`, `THETA_S_*.mat` and `OBSTIME_COA_daily.mat` are
  loaded once rather than inside every parfor iteration. Each MODIS GeoTIFF is
  read once per chunk of stations, not once per station.
* **QA decoding**: bit operations replace `dec2bin`/`bin2dec` strings.
* **theta_s**: the 0.05-deg field is cropped before up-sampling. The legacy code
  built a global 0.01-deg array (~5 GB) first. The values are identical.
* **Clean-up**: `eval`-based loading, `\` paths (Windows-only), deprecated
  `nanmean`/`nansum` and the external `FUN_GenDateList` are replaced. GA plotting
  is off, and GA runs can be seeded (`cfg.fit.seed`).

## Verification

`tests/run_tests.m` compares each optimised function with verbatim copies of
the legacy code (`tests/legacy_ref/`), on synthetic data (MATLAB R2025b,
14/14 passed):

| Component | Result |
|-----------|--------|
| Weighted mean, 25 (alpha, k) combinations, with gaps | equal to 1e-12, same NaN pattern |
| GA cost (R^2), 50 random parameter sets | equal to 1e-10 (relative) |
| CI half-width vs `ttest` | within single-precision rounding |
| QA mask, observation-time filling, theta_s cropping | identical |
| VI smoothing/interpolation (real `smoothn`, 5x5 and 25x25 cells) | identical (max diff 0), same NaN pattern |
| Disaggregation 5x5, k = 2 / 30 / 200 | max abs diff 1e-6 to 7e-6 m3/m3, no NaN mismatch |
| Disaggregation 25x25, k = 60 | max abs diff 3.8e-5 m3/m3, no pixel > 1e-4, no NaN mismatch |

The remaining differences come from single-precision summation order. GA is
stochastic, so the tests check the cost function and the constraints rather
than identical optima. In the VI step `smoothn` dominates the run time, so the
per-station computation is no faster; that step gains from reading each
GeoTIFF once instead of once per station.

## Known issues in the legacy method

See `docs/KNOWN_ISSUES.md`. The most important:

1. **The dVI term is read at the wrong time step.** All legacy versions index
   `vi_fine` by the loop counter `t` instead of the processed day. The VI change
   therefore comes from about 365 - k days earlier. The default here keeps the
   legacy behaviour for reproducibility; `cfg.disagg.deltaVIIndex = 'corrected'`
   fixes it.
2. The upper bound in the bias correction is the theta_s of one pixel, the last
   in the cell (`cfg.disagg.maxSMMode = 'cellmax'` gives an alternative).

## Layout

```
legacy/            original code, unchanged (see docs/CODE_MAP.md)
external/          smoothn.m (Garcia), unmodified
src/+smd/          package: config, kernels, pipeline steps
scripts/           run_usa_pipeline.m, run_remedhus_pipeline.m
tests/             test_equivalence.m, run_tests.m, bench_speed.m, legacy_ref/
docs/              CODE_MAP.md, KNOWN_ISSUES.md
```

Not ported (use the legacy scripts): ISMN reading (`a3_Read_ISMN.m`),
REMEDHUS input preparation (`a1`, `a2`), and evaluation and figures (`b1`-`b5`).
