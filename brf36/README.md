# Can a bivariate filter improve the 36 km PGMN drydown?

**Correcting initial moisture and the recession rate reduced four-day decline MSE by 20.62% but increased moisture MSE by 23.28%.** Changing the initial value accounted for most of the deterioration. We retain the existing daily SMAP L3 series with PGMN fills as the parent for the [1 km WBM and vegetation experiment](../wbm_vi/README.md).

We adapted the bivariate recursive filter (BRF) of [Sinha et al. (2024)](https://doi.org/10.1029/2022WR034019) to daily data. Calibration used 2020 to 2022. Each 2023 or 2024 prediction excluded the target ISMN network, its test cells and donors within 108 km of the target. This is a retrospective evaluation of rain-defined windows at 36 km. The original paper uses a different product and sampling interval.

![Mean decline and paired MSE reductions for the six test networks](results/skill.png)

## Independent station comparisons

The primary analysis covers 226 distinct parent cells and 1,777 network-cell windows across ARM, RSMN, SCAN, SMOSMANIA, SNOTEL and USCRN. Windows at different locations may share a storm. Only 913 merged curves passed the fit screen. The other 864 retained their original values. Both reference and merged curves passed in 698 windows. Reference quality never triggers a correction.

Errors below are RMSE in m³/m³, averaged as MSE within cell, within network and across networks before taking the square root. Moisture refers to days 1 to 4. Decline is the difference between day 0 and day 4.

| Method | Moisture | Four-day decline | Daily change |
|---|---:|---:|---:|
| SMAP with PGMN fills | 0.09017 | 0.06711 | 0.04158 |
| Fitted curve | 0.08961 | 0.06653 | 0.03778 |
| Marginal quantile mapping | 0.10019 | 0.05982 | 0.03648 |
| BRF | 0.10011 | 0.05979 | 0.03647 |
| BRF rate only | 0.09099 | 0.05982 | 0.03648 |
| BRF initial moisture only | 0.09973 | 0.06648 | 0.03778 |
| Merged start plus WBM changes | 0.09725 | 0.04449 | 0.01553 |

The 95% spatial block interval for BRF spans a 15.32% to 28.59% rise in moisture MSE and a 17.75% to 24.15% reduction in decline MSE. Decline improved in all six networks. Moisture deteriorated in five. These signs persisted in both years and across the two rainfall clocks. The additional reduction over marginal quantile mapping was 0.15% for moisture (−0.78 to +1.36%) and 0.094% for decline (+0.035 to +0.205%).

[Scores](results/scores.csv) · [Paired intervals](results/paired.csv) · [Networks](results/networks.csv) · [Sensitivities](results/sensitivity.csv) · [Leave one network out of scoring](results/omit_network.csv)

## Why did the endpoints disagree?

1. **Changing the starting value moved the whole curve.** Adjusting only the initial value increased moisture MSE by 22.34%. Adjusting only the rate increased it by 1.84% (−2.26 to +4.15%) while reducing decline MSE by 20.55%.
2. **Mean rates moved closer to the observations.** In the 698 paired fits, mean rate shifted from 0.317 to 0.191 day⁻¹ against 0.201 day⁻¹ in situ. The correlation of rate with initial moisture shifted from +0.145 to −0.019 against −0.141 in situ. Event-level rate correlation with observations fell from 0.182 to 0.096. [Parameters](results/parameters.csv) · [Joint structure](results/joint.csv)
3. **Individual events remained difficult to distinguish.** After removing each network-cell mean, the correlation of four-day decline with observations was 0.246 for the merged series, 0.214 for BRF and 0.259 for WBM. All three had larger anomaly MSE than predicting zero anomalies. This diagnostic uses the observed sample means in scoring only. [Event tracking](results/event_tracking.csv) · [Mean profiles](results/profile.csv)
4. **Source transitions carried larger errors.** Among 1,654 windows containing both pair types, the mean absolute error of daily change rose from 0.01932 to 0.03493 m³/m³ on a switch between SMAP and PGMN. The paired increase was 0.01560 (0.01366 to 0.01800). For BRF the increase was 0.01135, and for WBM it was −0.00035. The comparison is observational. [Transitions](results/transitions.csv)

## Additional test with a fixed five-day mean

In an exploratory reconstruction, preserve the five-day average of the merged observations and substitute different temporal profiles. Positive scores indicate a decrease in MSE relative to the original series.

| Profile | Moisture | Four-day decline |
|---|---:|---:|
| Constant over five days | +3.49% | +39.88% |
| Centred BRF | +1.11% | +20.62% |
| Centred WBM | +4.35% | +56.05% |
| Mean historical profile from other networks | +4.94% | +66.05% |
| WBM on filled days only | +0.04% | +10.28% |

The fixed profile has no event-specific amplitude within each grid cell. Its performance illustrates how a better typical decline can reduce aggregate errors. The first four reconstructions change native retrievals and require future observations. When native SMAP values were held fixed, moisture skill was +0.04% (−0.24 to +0.55%). These results offer little support for replacing the operational fill.

[Profile tests](results/shapes.csv) · [Network detail](results/shape_networks.csv) · [Sensitivity](results/shape_sensitivity.csv) · [Methods](METHODS.md) · [Earlier Texas pilot](../texas_drydown/README.md)
