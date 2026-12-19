# Do long-term Sentinel-1 returns identify the wetter 1 km pixel?

**Sentinel-1 identified the wetter pixel in 11 of 23 pairs (47.8%). SoilGrids identified it in 10 (43.5%).** The difference of 4.3 percentage points had a 95% paired bootstrap interval of −15.0 to +21.7 points. A longer radar record did not improve the result. We found no consistent advantage over SoilGrids for these locations.

![Correctly ordered pairs, agreement between the maps, and sensitivity to record length](results/order.png)

## What the test measures

Each pair contains two nominal 1 km pixels in the same 9 km tile. We asked which pixel had higher mean surface soil moisture on matched dates from June to September 2024. We reproduced the [previous SoilGrids comparison](../simple_offsets/README.md) with 23 pairs from 20 distinct 36 km parents across four networks and 2,193 pair-days. Both pixels had observations on at least 30 matching calendar dates in both 2023 and 2024. The previous summer provides a check on the persistence of the observed order.

The Sentinel-1 score is the average of the 2021, 2022 and 2023 summer median VV returns in dB, computed on one relative orbit and pass direction per parent. A larger return predicts wetter soil. SoilGrids predicts that the pixel with greater 0 to 5 cm water retention at 33 kPa is wetter. Neither method uses local fitting. ISMN supplies the validation reference. [Methods, data sources and reproduction](METHODS.md)

## What persisted?

- **Ground observations** placed the same pixel first in 19 of 23 pairs in 2023 and 2024.
- **Radar observations** placed the same pixel first in each of three earlier summers in 19 of 23 pairs. Only 10 of these 19 orders agreed with 2024 soil moisture.
- **Both orders were stable** in 16 pairs. In those pairs, Sentinel-1 agreed with the ground observations in 8 cases. Stable spatial structure alone did not identify which pixel was wetter. [Pass and stability checks](results/passes.csv)

In 18 of the 23 primary pairs, Sentinel-1 and SoilGrids made the same choice. Both were right in eight and both were wrong in ten. Of the five disagreements, Sentinel-1 was correct in three. The small advantage is sensitive to sample composition. SNOTEL provided 18 pairs. Omitting that network left the two methods tied. [Network checks](results/networks.csv)

## Robustness

| Sample | 36 km parents | Pairs | Sentinel-1 correct | SoilGrids correct |
|---|---:|---:|---:|---:|
| 2022 within 9 km, matched summers | 15 | 17 | 8 | 8 |
| 2023 within 9 km, matched summers | 17 | 19 | 9 | 7 |
| **2024 within 9 km, matched summers** | **20** | **23** | **11** | **10** |
| 2024 within 9 km, target summer only | 21 | 32 | 16 | 17 |
| 2024 within 36 km, matched summers | 49 | 137 | 66 | 69 |
| 2024 within 36 km, target summer only | 50 | 159 | 77 | 87 |

The wider samples include the local pairs. The target-only reference removes the prior-summer availability requirement and recomputes the observed mean on all shared dates in the target summer. These rows overlap and should not be added. The earlier years are retrospective checks at sites selected using 2024 availability. The [complete scores](results/scores.csv) also include REMEDHUS and the earlier Texas pilot as separate groups.

The 23 primary pairs had a median of 30 joint radar passes, with a minimum of 28. Requiring simultaneous passes in each pair changed no ranking. Using one, three or five historical summers correctly ordered 12, 11 and 11 of the same 23 pairs. One additional parent lacked the full five-year history on the selected orbit. This reduced the wider duration comparison from 137 to 134 pairs. [Record length](results/duration.csv)

## Implication for downscaling

Do not use the uncalibrated long-term VV level to assign a 1 km moisture correction on this evidence. The signal can reflect persistent roughness and vegetation differences. Persistent sensor and site effects can also influence ISMN order. The comparison cannot separate those mechanisms. It evaluates relative wetness at sampled locations and supplies no estimate of volumetric accuracy or daily change.

## Data checks

The remote run used 2,282 distinct Sentinel-1 RTC frames across the three evaluation years, adjacent frames and duration checks. It produced 208 nonempty two-band GeoTIFFs across the main and sensitivity runs. The bands contain the VV statistic and within-tile percentile. Independent checks recovered the seasonal medians, tested raster masks and ordering, and verified the archive membership, matched-day counts and correct choices.

[Coverage by site](results/coverage.csv) · [Source resolution checks](results/resolution.csv) · [Verification counts](results/checks.csv)

The radar data, station series, per-pair results and spatial files remain in the private research archive.
