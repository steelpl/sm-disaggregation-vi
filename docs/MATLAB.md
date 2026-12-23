# Vegetation-based disaggregation in MATLAB

[Project overview](../README.md) · [Open example in MATLAB Online](https://matlab.mathworks.com/open/github/v1?repo=steelpl/sm-disaggregation-vi&file=example_disaggregation.m) · [Code map](CODE_MAP.md) · [Legacy issues](KNOWN_ISSUES.md)

Run [example_disaggregation.m](../example_disaggregation.m) from the repository root in base MATLAB R2020a or later. It fits one synthetic 0.25° cell and distributes its moisture to 25 cells over 730 days. No observational data are required for the example.

![Synthetic coarse moisture, fine NDVI and the resulting disaggregation](figures/banner.png)

The illustration uses synthetic inputs for nine coarse cells on one day. [Source](make_banner.m)

## Original study

[Kim et al. (2017)](https://doi.org/10.1109/LGRS.2017.2725945) related exponentially weighted daily moisture to NDVI at 0.25°, then applied local changes in vegetation to estimate 0.05° soil moisture. Each fine field was shifted to recover its coarse mean. The code also supports 0.01° output and a ratio fallback.

The paper used ESA CCI SM v02.2 and MODIS MOD13Q1 over 2010 and 2011 with a year of warm-up. Evaluation used 177 US ISMN stations and 17 REMEDHUS stations. For the later ISMN water balance study, see [M1](../m1_resolution/README.md).

**Before interpreting a rerun**, check the time index of the vegetation difference and the saturation bound. Default settings reproduce the legacy implementation. The alternatives `cfg.disagg.deltaVIIndex = 'corrected'` and `cfg.disagg.maxSMMode = 'cellmax'` change those assumptions. [Details and other limitations](KNOWN_ISSUES.md)

## Running with archived data

```matlab
% From the repository root
setup_paths
cd <folder with the legacy inputs>
run_usa_pipeline     % or run_remedhus_pipeline
```

Configure the [US station driver](../scripts/run_usa_pipeline.m) or [REMEDHUS grid driver](../scripts/run_remedhus_pipeline.m) and [defaults](../src/+smd/config.m). Inputs include `SM_COA_daily.mat` and `OBSTIME_COA_daily.mat`. The legacy scripts still handle ISMN reading, REMEDHUS input preparation and evaluation.

| Task | Requirements |
|---|---|
| Example, fitting, disaggregation | Base MATLAB. With Global Optimization Toolbox the default solver uses the genetic algorithm, otherwise a profile search. |
| Vegetation and saturation grids | Image Processing Toolbox and included [smoothn](../external/smoothn.m). Mapping Toolbox supports `readgeoraster` with `imread` as fallback. |
| Parallel execution | Optional Parallel Computing Toolbox |
| Legacy equivalence tests | Statistics and Machine Learning, Image Processing and Global Optimization toolboxes |

## Verification and citation

Run [run_tests.m](../tests/run_tests.m) for equivalence checks and [bench_speed.m](../tests/bench_speed.m) for timing. The [original verification record](https://github.com/steelpl/sm-disaggregation-vi/blob/c9a6d964595e858c9bfd88cd3a8d67982a50aef5/README.md#verification) covers MATLAB R2025b, solver differences and benchmark results. Solver agreement on synthetic inputs does not establish accuracy at ISMN stations.

```bibtex
@article{Kim2017GRSL,
  author = {Kim, Seokhyeon and Balakrishnan, Keerthana and Liu, Yi and Johnson, Fiona and Sharma, Ashish},
  title = {Spatial Disaggregation of Coarse Soil Moisture Data by Using High-Resolution Remotely Sensed Vegetation Products},
  journal = {IEEE Geoscience and Remote Sensing Letters},
  year = {2017},
  volume = {14},
  number = {9},
  pages = {1604--1608},
  doi = {10.1109/LGRS.2017.2725945}
}
```
