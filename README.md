# sm-disaggregation-vi

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=steelpl/sm-disaggregation-vi&file=example_disaggregation.m)

<p align="center">
  <img src="docs/figures/banner.png" alt="Coarse 0.25-deg soil moisture plus fine-scale NDVI gives soil moisture at 0.01 deg" width="900">
</p>

*Coarse soil moisture (left) is distributed within each 0.25-deg cell (white
lines) using fine-scale NDVI (middle). Each cell keeps its coarse mean, while
the fine pattern follows vegetation (right). Synthetic data for 3 x 3 cells on
one day; drawn by `docs/make_banner.m` with the package code.*

MATLAB code for disaggregating coarse (0.25 deg) satellite soil moisture with
high-resolution MODIS NDVI alone, without land surface temperature. This is the
code behind:

> Kim, S., Balakrishnan, K., Liu, Y., Johnson, F., & Sharma, A. (2017).
> Spatial disaggregation of coarse soil moisture data by using high-resolution
> remotely sensed vegetation products. *IEEE Geoscience and Remote Sensing
> Letters*, 14(9), 1604-1608. https://doi.org/10.1109/LGRS.2017.2725945

The repository holds:

* `legacy/`: an exact snapshot of the original analysis folder (MATLAB R2016a,
  345 files), kept for provenance;
* `src/+smd/`: an optimised, documented re-implementation of the final
  pipelines (`USA_NEW` station mode, `REMEDHUS` grid mode);
* `tests/`: equivalence tests against verbatim copies of the legacy kernels,
  and a benchmark.

Data files (`*.mat`, `*.tif`) are not versioned.

[**1 km SMAP and HLS pilot**](pilot/README.md) compares the disaggregation with its 36 km parent at 53 ISMN stations in Texas and Spain.

[**108 km to 36 km spatial recovery test**](pilot_108to36/README.md) compares the original inversion with spatially fitted HLS predictors, using withheld SMAP maps in Texas and Spain.

[**Regional transfer and 1 km station retest**](spatial_transfer/README.md) evaluates land properties, antecedent rain and HLS NDVI on 2,949 regional blocks, five additional HLS sites and 53 ISMN stations.

[**Fine-scale recovery and rainfall memory**](fine_recovery/README.md) tests whether finer soil, terrain, land cover and rainfall inputs recover observed contrasts inside 9 km areas.

[**Texas CHELSA experiment**](texas_chelsa/README.md) tests daily rainfall patterns against MRMS and the effect of rainfall resolution on 1 km soil moisture against TxSON observations.

[**Texas drydown pilot**](texas_drydown/README.md) tests whether local recession rates recur, can be predicted at withheld sites, and survive PGMN gap filling.

[**36 km drydown correction**](brf36/README.md) tests the bivariate recursive filter with PGMN fills across six held-out ISMN networks.

[**1 km WBM and vegetation experiment**](wbm_vi/README.md) estimates local rates and offsets from HLS, enforces the daily parent mean and tests whether feedback improves spatial prediction.

[**Updating local moisture offsets and drying rates**](wbm_update/README.md) compares fixed, one-time and repeated coefficient updates with parent observations or earlier measurements outside each test area.

[**Independent 1 km evaluation**](independent_recovery/README.md) tests Sentinel-1 corrections, local drying rates and the transfer of persistent moisture offsets to three additional ISMN networks.

[**Estimating persistent 1 km offsets**](local_bias/README.md) evaluates three years of HLS vegetation data, SoilGrids and terrain with whole ISMN networks withheld. It also tests paired stations sharing a pixel.

[**SMAP L4 recovery from 36 km to 9 km**](l4_recovery/README.md) compares the original VI inversion, a common water balance model, joint bias correction and separate roles for soil and vegetation. It evaluates full L4 fields and matching ISMN observations.

[**Downscaling to 1 km with historical SMAP L4**](l4_downscale/README.md) tests three summers of 9 km offsets, WBM feedback and HLS drying rates against ISMN observations. It separates differences among 9 km cells from contrasts inside them.

[**A single soil map for 1 km wetness differences**](simple_offsets/README.md) tests fixed and proportional offsets with PGMN. The ISMN comparisons cover paired locations inside 9 km tiles, additional sites and five summers.

[**Long-term Sentinel-1 and 1 km wetness order**](s1_order/README.md) compares the ordering of nearby ISMN pixels from prior summers of VV backscatter and a single SoilGrids retention map.

[**Sentinel-1 wetting and drying contrasts at 1 km**](s1_response/README.md) tests whether rainfall-conditioned VV differences identify the wetter pixel in ISMN pairs. It separates multistorm contrasts from directly observed transitions.

[**Independent ISMN test of the Sentinel-1 drying contrast**](s1_holdout/README.md) evaluates 1 km wetness order in summer 2025 outside all 53 earlier parent cells. The drying contrast ranked 6 of 17 local pairs correctly.

[**Drainage position and persistent 1 km wetness order**](physical_order/README.md) tests lower HAND and soil retention at new ISMN sites. Fifty of 60 local pairs retained their observed order across summers. Lower HAND correctly identified the wetter pixel in 26.

[**Reproducibility of ISMN wetness order at 1, 3 and 9 km**](scale_support/README.md) splits monitoring locations in each cell into disjoint groups. At 1 km, agreement across summers averaged 82.3% with the same locations and 33.9% with different locations.

[**Spatial agreement of ISMN soil moisture anomalies at 1, 3 and 9 km**](anomaly_support/README.md) compares daily departures from each group's historical summer mean. At 1 km, spatial agreement rose from 50.0% to 58.2% across nine pairs. Excluding three pairs sharing a constant series reduced the gain to 0.5 percentage points.

[**Texas M1 water balance at 1 km**](texas_m1/README.md) applies the archived 36 km WBM parameters to 1,296 cells. Averaging MRMS to 9 km gave the lowest spatial error across the parent. Within 9 km tiles, 1 km rainfall increased spatial MSE by 4.79% relative to 9 km rainfall.

[**Texas M2 with variable WBM response depth**](texas_m2/README.md) uses one SoilGrids map. Spatial MSE across the parent fell by 2.16% with 9 km rain and 3.27% with 1 km rain relative to M1. Within 9 km tiles, both paired intervals included zero.

[**Geographic transfer of M2 beyond Texas**](m2_transfer/README.md) tests the fixed depth rule in 2023 and 2024. The two tiles with at least three reporting pixels and complete soil maps favoured different models. The broader result was sensitive to one SNOTEL parent.

[**Apparent depth from isolated storms**](event_depth/README.md) compares 801 station events with the M2 depth rule. Signed responses to rain showed moderate persistence. SoilGrids did not reliably explain apparent depth. M2 improved daily station changes but showed no clear spatial advantage over M1.

[**One spatial multiplier fitted in Texas**](common_alpha/README.md) tests a fixed correction in 21 other 36 km cells. The correction reduced station-level daily change errors but did not improve the spatial distribution of moisture levels over M1.

[**Spatial detail in M1 at 1, 3 and 9 km**](m1_resolution/README.md) tests one moisture field at multiple resolutions. The 3 km contrasts inside 9 km blocks correlated with ISMN observations. No refinement significantly reduced spatial MSE in the primary tests.

## Reference publication

Please cite the paper above when using this code.

```bibtex
@article{Kim2017GRSL,
  author  = {Kim, Seokhyeon and Balakrishnan, Keerthana and Liu, Yi and
             Johnson, Fiona and Sharma, Ashish},
  title   = {Spatial Disaggregation of Coarse Soil Moisture Data by Using
             High-Resolution Remotely Sensed Vegetation Products},
  journal = {IEEE Geoscience and Remote Sensing Letters},
  year    = {2017},
  volume  = {14},
  number  = {9},
  pages   = {1604--1608},
  doi     = {10.1109/LGRS.2017.2725945}
}
```

**Study summary.** At each coarse cell, a time-aggregated (exponentially
weighted, n-day) soil moisture is related linearly to NDVI. The decay
coefficient, window length, slope and intercept are chosen to maximise R^2.
The relation is then written in differenced form: the day-to-day change in the
weighted mean equals the slope times the day-to-day NDVI change. Applied to
each 0.05-deg subgrid cell with the coarse-cell parameters, it gives daily fine
SM, which is shifted so that the subgrid mean equals the coarse value. Days
without a full window, or with a wide confidence interval on the coarse window
mean, fall back to distribution by the fine-to-coarse NDVI ratio. In the paper:

| Item | Paper |
|------|-------|
| Coarse SM | ESA CCI SM merged product v02.2, daily, 0.25 deg |
| Vegetation | MODIS MOD13Q1 NDVI (16-day), resampled to 0.25 and 0.05 deg, gap-filled by 3-D DCT-PLS (`smoothn`, s = 1e-6), linearly interpolated to daily |
| Period | January 2010 to December 2011, plus one year of warm-up data |
| Evaluation | ISMN stations, shallowest layer: CONUS (177 stations) and REMEDHUS, Spain (17 stations) |
| Benchmark | VTCI-based disaggregation (Peng, Niesel and Loew, 2015), which also needs LST |

**Paper vs code.**

| Paper element | Code |
|---------------|------|
| Weighted SM mean, linear NDVI relation, parameters by max R^2 | `smd.weighted_avg`, `smd.r2_legacy`, `smd.fit_params_ga` (GA) |
| Differenced form applied to subgrid cells | `smd.disaggregate_cell` |
| Mean-matching to the coarse value | `smd.bias_correct` |
| Warm-up, confidence-interval fallback, NDVI-ratio fallback | `smd.disaggregate_cell`, `smd.ci_halfwidth` |
| NDVI gap filling and daily interpolation | `smd.vi_to_daily` (`external/smoothn.m`) |

Points where the code goes beyond, or differs from, the paper:

* The paper's differenced form uses the NDVI change of the same day. The
  legacy code takes it at the wrong time step (known issue 1 below), so the
  published results may not reflect the method as described.
* The mean-matching in the code is iterative and clips values to [0, theta_s]
  using a saturated soil moisture field. The paper describes no saturation
  constraint.
* The code also produces 0.01-deg output (`FINE`); the paper reports 0.05 deg only.

## Quick start

### In the browser (MATLAB Online)

1. Click **Open in MATLAB Online** above and sign in with a MathWorks account
   (a free account is enough).
2. Accept the prompt to clone the repository.
3. Run `example_disaggregation.m`. It fits the parameters on a synthetic
   0.25-deg cell, disaggregates it to 0.05 deg (25 pixels, 730 days) and draws
   a figure, in about 5 s. No toolbox or external data is needed.

MATLAB Online basic (free) allows 20 h per month, 15 min of continuous
computation and a 15 min idle timeout, which is ample for the example.

### On a local MATLAB

```matlab
cd sm-disaggregation-vi
example_disaggregation                 % synthetic example, base MATLAB

setup_paths
cd <folder with the legacy inputs>      % SM_COA_daily.mat, OBSTIME_COA_daily.mat, ...
run_usa_pipeline                       % or run_remedhus_pipeline
```

Edit the settings block at the top of the driver scripts. All defaults are in
`smd.config`. Outputs keep the legacy folder, file and variable names, so the
legacy evaluation and plotting scripts (`b1`-`b5`) can read them unchanged.

### Requirements

| Part | Needs |
|------|-------|
| `example_disaggregation.m`, parameter fitting, disaggregation | Base MATLAB (R2020a or later). With the Global Optimization Toolbox the parameters are fitted by GA as in the study; without it `smd.fit_params_profile` is used (see below). |
| VI preparation (`smd.vi_to_daily`, `smd.prepare_vi_station`) | Image Processing Toolbox (`imguidedfilter`); Mapping Toolbox for `readgeoraster` (falls back to `imread`); `smoothn.m` (Garcia, 2010), included unmodified in `external/` |
| theta_s resampling, grid filtering (`smd.crop_theta_s`, `smd.filter_grid`) | Image Processing Toolbox (`imresize`, `imfilter`, `fspecial`, `imguidedfilter`) |
| Parallel runs | Parallel Computing Toolbox, optional |
| `tests/` | Statistics and Machine Learning, Image Processing and Global Optimization toolboxes (the verbatim legacy reference code uses them) |

`matlab.codetools.requiredFilesAndProducts` still lists the Optimization and
Global Optimization toolboxes for the example, because `fit_params_ga` contains
the GA branch (`optimoptions`, `ga`). That branch runs only when the toolbox is
installed and licensed.

## Running without toolboxes: changes and checks

| Change | Replaces | Check (MATLAB R2025b) |
|--------|----------|-----------------------|
| `smd.t_quantile` (beta-distribution relation, `betaincinv`) | `tinv` (Statistics) in `smd.ci_halfwidth` | 700 cases, df 0.5 to 500: max abs diff 6.7e-14; `ci_halfwidth` vs `ttest` on 500 single-precision samples: max rel diff 1.8e-6 |
| `smd.box_ls` (box-constrained 2-parameter least squares, exact) | inner fit of L and I | 300 random cases (274 constrained) vs `lsqlin`: SSR difference at most 2.8e-14 |
| `smd.fit_params_profile`: all integer k, `fminbnd` on alpha, `box_ls` for L and I; chosen by `fit_params_ga(..., 'Solver', 'auto')` when GA is unavailable | `ga` (Global Optimization) | see below |
| `example_disaggregation.m`, `smd.synthetic_cell` | (new) | runs in 5 to 6 s with the GA path (fit 3.6 s, two disaggregation runs 0.45 s) |

With the toolbox present nothing changes: the default (`'auto'`) path is the GA,
and its disaggregation of the example cell matches the verbatim legacy code to
6.7e-6 m3/m3 with an identical NaN pattern. The test suite still passes 14/14.

**GA vs base-MATLAB search** on ten synthetic cells (`simple` preset, GA seeded).
The synthetic VI was built from an exponentially smoothed SM with decay 0.97 and
slope 1/3, so alpha near 0.97 and L near 0.33 are the expected answers:

| | GA | profile search |
|---|---|---|
| R^2 reached | 0.895 to 0.976 | 0.974 to 0.992 (higher in all ten) |
| alpha | 0.973 to 0.980 | 0.969 to 0.977 |
| k (days) | 212 to 362 | 72 to 171 (R^2 is flat in k) |
| L | 0.20 to 0.29 | 0.33 to 0.35 |
| Time per cell | 0.9 to 2.8 s | 1.0 to 1.7 s |

Fine SM from the two parameter sets: RMS difference 0.015 to 0.021 m3/m3,
R = 0.91 to 0.95. The GA with default settings stopped short of the maximum in
every case and underestimated the slope. See `docs/KNOWN_ISSUES.md` (issue 9) for what this
may mean for the original parameters.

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
   therefore comes from about 365 - k days earlier, not from the same day as
   the paper's differenced form requires. The default here keeps the
   legacy behaviour for reproducibility; `cfg.disagg.deltaVIIndex = 'corrected'`
   fixes it.
2. The upper bound in the bias correction is the theta_s of one pixel, the last
   in the cell (`cfg.disagg.maxSMMode = 'cellmax'` gives an alternative).

## Layout

```
example_disaggregation.m   synthetic example (MATLAB Online button)
legacy/            original code, unchanged (see docs/CODE_MAP.md)
external/          smoothn.m (Garcia), unmodified
src/+smd/          package: config, kernels, pipeline steps
scripts/           run_usa_pipeline.m, run_remedhus_pipeline.m
tests/             test_equivalence.m, run_tests.m, bench_speed.m, legacy_ref/
docs/              CODE_MAP.md, KNOWN_ISSUES.md, make_banner.m, figures/
```

Not ported (use the legacy scripts): ISMN reading (`a3_Read_ISMN.m`),
REMEDHUS input preparation (`a1`, `a2`), and evaluation and figures (`b1`-`b5`).

## License

MIT License. See [LICENSE](LICENSE). `external/smoothn.m` keeps its original BSD licence (`external/LICENSE_smoothn.txt`).
