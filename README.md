# Soil moisture downscaling

**How much local detail can a soil moisture map support?** In the US station sample, the daily water balance captured part of the contrast between 3 km cells inside a 9 km block. None of the three tested refinements showed a clear reduction in spatial error. Keep the 36 km value as the reference for moisture levels.

| Start here | What you can check |
|---|---|
| [Read the ISMN evidence](m1_resolution/README.md) | Where finer maps help, how a fixed summer pattern performs, and what changes when the 9 km background comes from SMAP L4 |
| [Reproduce the comparison](m1_resolution/METHODS.md#reproduction) | Run the study from the archived states, verify the means and compare the same reporting locations |
| [Run the 2017 MATLAB example](docs/MATLAB.md) | Try the vegetation method with synthetic data, check legacy settings and find the citation |

## Earlier experiments by question

| Question | Experiments |
|---|---|
| How much does the station sample matter? | [Changing locations](scale_support/README.md) · [Anomalies](anomaly_support/README.md) · [Independent sites](independent_recovery/README.md) |
| Does finer rainfall help? | [CHELSA](texas_chelsa/README.md) · [Rainfall memory](fine_recovery/README.md) · [Texas M1](texas_m1/README.md) |
| Does a local response depth help? | [Texas M2](texas_m2/README.md) · [Transfer beyond Texas](m2_transfer/README.md) · [Storm response](event_depth/README.md) · [One multiplier](common_alpha/README.md) |
| Can we predict which location stays wetter? | [Soil retention](simple_offsets/README.md) · [Sentinel-1 means](s1_order/README.md) · [Storm response](s1_response/README.md) · [New sites](s1_holdout/README.md) · [Drainage position](physical_order/README.md) |
| Can coarse observations constrain local drying? | [Texas drying rates](texas_drydown/README.md) · [36 km filter](brf36/README.md) · [Water balance and vegetation](wbm_vi/README.md) · [Repeated updates](wbm_update/README.md) · [Local bias](local_bias/README.md) |
| Does skill transfer to a finer grid? | [HLS pilot](pilot/README.md) · [108 to 36 km](pilot_108to36/README.md) · [Regional transfer](spatial_transfer/README.md) · [L4 as reference](l4_recovery/README.md) · [Past L4 as input](l4_downscale/README.md) |

## Citation and data

The vegetation code accompanies [Kim et al. (2017), IEEE Geoscience and Remote Sensing Letters](https://doi.org/10.1109/LGRS.2017.2725945). The subsequent studies use different data and methods. Station records and gridded research inputs remain on the research drive. Only code, documentation, figures and summary tables are versioned for these studies.

[MIT license](LICENSE) · [BSD license for smoothn](external/LICENSE_smoothn.txt)
