# Can independent radar observations resolve 1 km soil moisture?

**The largest predictable component was a persistent difference between sampled pixels.** The 2023 station record helped predict this difference in 2024 at the same locations. Radar summaries transferred from other networks did poorly. Updating moisture with the latest radar return produced a small gain across 36 km parents, with no consistent gain inside a 9 km area.

This pilot extends the [WBM and vegetation feedback study](../wbm_update/README.md). It holds the WBM drying rate common to the 1,296 nominal 1 km pixels of each 36 km parent. A fixed 9 km soil and elevation offset and a spatial rain pulse form the reference. A single radar coefficient calibrated in Texas is frozen before the external evaluation. The maps retain the daily PGMN gap-filled SMAP L3 mean. [Methods and reproduction](METHODS.md)

![Error reductions and paired intervals for radar and historical offset corrections](results/validation.png)

## Test at new locations

We evaluated June through September 2024 at 52 shallow ISMN stations in 44 nominal 1 km pixels. The nine parents span SNOTEL (6), SOILSCAPE (2) and XMS-CAT (1). These networks were new to the 1 km evaluation. The daily test had 1,078 parent-days and 5,145 pixel-days. Local contrasts had just 16 distinct pixel pairs in seven parents. We evaluated the two previously used REMEDHUS parents separately.

Each entry is a percentage reduction in spatial mean squared error (MSE). A positive value favors the method on the left. Spatial MSE measures error in differences among sampled pixels of a parent or 9 km tile on the same morning. Intervals are 95% paired 30-day block intervals conditional on these locations and fitted models.

| Comparison | Across a 36 km parent | Within a 9 km tile | Spatial pattern of daily change |
|---|---:|---:|---:|
| Soil and elevation vs uniform | +2.01% | 0.00% | 0.00% |
| Common WBM rate, soil and rain vs uniform | +2.00% | −0.01% | +0.02% |
| Regional rainfall memory and soil vs uniform | +2.35% | +0.91% | −3.56% |
| Add current radar detail to common rate | +0.18% | −0.26% | −0.23% |
| Add current radar detail to regional rainfall memory | +0.19% | −0.26% | −0.20% |

- The main radar estimate was **+0.184%** (0.061% to 0.316%) across the parent and **−0.265%** (−0.866% to 0.152%) within tiles. Within 48 hours of a pass the estimates were +0.585% and −0.802%, respectively. Relative to the preceding pass, the latest pass gave +0.084% (−0.164% to 0.371%) across the parent on all days.
- Daily parent gains varied across SNOTEL (−0.07%), SOILSCAPE (+2.36%) and XMS-CAT (+0.79%). Omitting SOILSCAPE left +0.001%. The same correction raised MSE by 4.14% at the earlier REMEDHUS sites. The available data do not support applying a fixed radar gain everywhere.
- The main radar correction reduced median pixel time-series RMSE from 0.08827 to 0.08816 m³/m³. Median correlation fell from 0.466 to 0.463. The spatial results describe sparse station contrasts. They cannot establish accuracy throughout a 1 km cell.

[Coverage](results/coverage.csv) · [Comparisons](results/comparisons.csv) · [By parent and omitted network](results/sites.csv) · [Time series](results/temporal.csv) · [Block sensitivity](results/blocks.csv)

## Why do persistent differences matter?

The temporal mean of pairwise errors accounted for **65.5%** of the reference spatial MSE, rising to **74.8%** within 9 km. This decomposition uses the evaluation period for diagnosis only. It motivated a separate test of offset prediction over July through September 2024. All rows below use the same 3,884 pixel-days, with no observations from this evaluation interval used in fitting.

| Data used to predict an additional offset | Spatial RMSE (m³/m³) | MSE reduction vs common rate | 95% interval |
|---|---:|---:|---:|
| No extra offset | 0.05911 | 0.00% | |
| Other networks, soil and elevation | 0.05904 | +0.23% | −3.58% to +5.99% |
| Other networks, prior radar statistics | 0.06027 | −3.96% | −5.23% to −2.65% |
| Other networks, land and radar | 0.05977 | −2.22% | −7.12% to +4.94% |
| June 2024 ground data at target pixels | 0.05324 | +18.88% | −7.78% to +37.37% |
| Summer 2023 ground data at target pixels | 0.04732 | **+35.91%** | +30.79% to +43.98% |

Historical observations were sufficient at 36 of the 44 pixels for the last row. We left uncalibrated pixels in the test. The same correction reduced within-tile MSE by 25.23% and increased the spatial MSE of daily changes by 0.62%. Persistent sensor offsets and point-to-pixel differences could also explain part of the apparent gain. The 35.91% figure applies to locations with historical support and the unchanged pixels evaluated alongside them. It cannot be transferred to an ungauged map.

[Error decomposition](results/decomposition.csv) · [Historical correction](results/history.csv) · [Network exclusion](results/offset_transfer.csv) · [Training networks](results/donors.csv)

## Can we resolve drying rates?

The selected Sentinel-1 tracks had a median revisit interval of 12 days. No same-track pair spanned four days. We checked effective log rates using independently measured soil moisture at the start and end of rain-screened windows. The stricter local rain screen yielded eight events with 39 pixel-events in five parents. The correlation of effective map rates with observed within-event rates was 0.044 for the common-rate reference and 0.012 after radar correction. The latter reproduced 3.5% of observed spatial variation in RMS terms. These endpoint rates incorporate all map adjustments and wetting.

Historical rate contrasts showed some persistence in the six local events with a prior comparison. Requiring two historical events per pixel left three events in two parents and reversed the sign of the estimated skill. The available sample cannot support a transferable local drying coefficient. [Storm estimates](results/drydowns.csv)

**Research decision.** Retain a common drying rate as the control. Keep regional rainfall memory as a spatial benchmark and evaluate daily changes separately. Before adding rate parameters, test whether persistent offsets survive a change of sensor and a change of site within the same 1 km pixel. A useful next design would separate instrument effects, within-pixel representativeness and differences between pixels using replicated instruments and withheld stations.

[Calibration](results/calibration.csv) · [Map conservation](results/conservation.csv) · [Independent checks](results/checks.csv)
