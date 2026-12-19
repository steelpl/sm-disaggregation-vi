# Can one soil map recover 1 km moisture differences?

**The observed order of wet and dry locations often persisted, but the 33 kPa retention map identified the wetter pixel in only 10 of 23 pairs.** In the same pairs, the wetter pixel in summer 2023 remained wetter in 19 cases in summer 2024. These are point measurements in separate 1 km pixels inside a common 9 km tile. Persistent sensor or site effects could contribute to this result.

![Observed wetness order across summers and spatial MSE reduction within 9 km tiles](results/validation.png)

The experiment retained the daily 36 km SMAP L3 mean with PGMN gap filling. We used one static [SoilGrids map of water content at 33 kPa suction, 0 to 5 cm](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/wv0033/). The **fixed offset** adds the local retention departure from the parent mean. The **proportional** version multiplies the parent moisture by the local-to-parent retention ratio. Both enforce the same bounds and parent mean. Neither uses station data in prediction or requires local fitting. [Equations and reproduction](METHODS.md)

## Comparison at the previous sites

The [historical L4 experiment](../l4_downscale/README.md) provides the matched baselines. The primary sample comprises 52 stations in 44 pixels and nine parents during June to September 2024. The spatial score covers 1,078 parent-days and 5,145 pixel-days. The within-9 km score covers seven parents and 1,023 tile-days.

Positive values indicate lower MSE than uniform allocation of the 36 km value. Spatial MSE removes each day's mean error over the observed pixels. Within-9 km MSE removes the mean error separately in each 9 km tile. Absolute RMSE retains the full error and is in m³/m³.

| Method | Spatial MSE reduction | Within 9 km | Absolute RMSE |
|---|---:|---:|---:|
| Uniform allocation | 0.00% | 0.00% | 0.09052 |
| Original VI inversion | −52.38% | −29.16% | 0.10314 |
| Common WBM | +2.00% | −0.01% | 0.09083 |
| Previous summer L4 offsets | +5.08% | 0.00% | 0.09356 |
| Three summers of L4 offsets | +4.43% | 0.00% | 0.09357 |
| WBM, L4 and HLS drying rates | +1.86% | −1.30% | 0.09459 |
| Fixed offset | −8.73% | −11.30% | 0.09592 |
| Proportional | −1.98% | −4.46% | 0.09229 |

L4 alone supplies a spatial pattern at 9 km. Its value is constant within each tile. At the original sites the alignment of the fixed offset with observed within-tile differences was negative (−0.207). Multiplying these same deviations by any positive constant would still increase local MSE. [Contrast decomposition](results/contrast.csv)

## Geographic and temporal checks

We screened 126 additional candidate parents from the station archive. In 41, two distinct pixels reported on at least 60 days. Eleven met the original three-pixel criterion, and 14 had at least two reporting pixels in a common 9 km tile on 60 or more days. These subsets overlap. The table gives each parent equal weight and excludes the two REMEDHUS parents and the earlier Texas summer, which are reported separately in the [full scores](results/scores.csv).

| June to September 2024 | Parents | Fixed offset | Proportional |
|---|---:|---:|---:|
| Additional sites, spatial | 11 | +4.75% | +2.46% |
| Additional sites, within 9 km | 14 | +9.15% | +6.89% |
| Combined, spatial | 20 | −2.25% | +0.15% |
| Combined, within 9 km | 21 | −0.60% | +1.48% |
| Combined, absolute MSE reduction | 20 | −11.30% | −3.52% |

The additional sites reverse the main spatial result. Pooling the two samples gives 32 local pairs over 2,608 tile-days. Of those, 23 pairs in 20 parents also met the two-summer overlap requirement for the order diagnostic. In the full 2024 local sample, the proportional estimate improved MSE in 11 of 21 parents. Its 95% parent-resampling interval spans −6.32% to +10.62%. Sixteen of the 21 parents belong to SNOTEL. Giving the four networks equal weight yields −0.51%, and excluding SNOTEL yields −6.96%. The remaining five parents offer limited geographic support.

Across 2020 to 2024, the proportional within-tile MSE reductions in the available sample were −4.39%, +5.91%, +7.15%, −1.86% and +1.48%. Only 12 parents met the local criterion in all five summers, all in SNOTEL. For these 12 parents, reductions ranged from −7.16% to +9.03%. The geographic and temporal checks are retrospective sensitivity analyses.

**Decision.** Retain uniform allocation as the reference for 1 km claims. The simple retention map does not provide a reliable spatial correction across sites. The next useful test for a candidate map is whether it can locate the wetter pixel on independent pairs before any adjustment to the magnitude of the contrast.

## Audit trail

- [Candidate counts](results/screen.csv), [site support](results/support.csv) and [wetness order](results/ordering.csv)
- [Network sensitivity](results/networks.csv) and [five summers](results/summers.csv)
- [Coverage and bounds](results/grids.csv) and [independent checks](results/checks.csv)

The analysis reproduced 90 archived benchmark rows. We independently recovered spatial losses from pair differences for 176 parent, method and scope combinations. Across 106 exported GeoTIFFs the maximum absolute error in the reconstructed 36 km mean was below $9\times10^{-10}$ m³/m³. The research computer holds the private observations, intermediate arrays and rasters.
