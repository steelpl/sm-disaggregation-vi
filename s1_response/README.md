# Can post-rain Sentinel-1 contrasts recover local wetness order?

**The combined response correctly ranked 14 of 23 pixel pairs in summer 2024, compared with 11 for long-term VV and 10 for SoilGrids.** This gain varied across years. In 2023 the same procedure ranked fewer pairs correctly than either comparator. These results do not establish a transferable improvement at 1 km.

![Correctly ordered ISMN pixel pairs in 2024 and the change from long-term VV across three summers](results/comparison.png)

## A simple score

For each 1 km pixel, use only the three summers before evaluation. Sort Sentinel-1 VV observations by hourly NOAA AORC precipitation in the enclosing 9 km tile. Use the median VV in dB during each of three conditions.

- $W$ follows at least 5 mm during the preceding 48 hours.
- $M$ follows at most 1 mm in the last 48 hours and at least 5 mm in the previous four days.
- $D$ follows at most 1 mm in six days.

Predict that the higher value of $(W+M)/2-D$ identifies the wetter pixel. This averages the initial contrast with the dry baseline and the contrast retained during drying. A fixed offset in VV cancels. ISMN provides the independent measurement reference. The score contains no fitted parameters. [Input sources, equations and reproduction](METHODS.md)

## Results on matched ISMN pairs

Each row compares exactly the same pairs for all methods in that row. Both pixels must lie in the same 9 km tile. The target is the observed summer mean order on dates shared with the preceding summer. The US sites were originally selected using 2024 availability.

| Target | Parents | Pairs scored / eligible | Combined | Long-term VV | SoilGrids |
|---|---:|---:|---:|---:|---:|
| 2022 | 13 | 15 / 17 | 9 (60.0%) | 6 (40.0%) | 6 (40.0%) |
| 2023 | 15 | 17 / 19 | 6 (35.3%) | 8 (47.1%) | 7 (41.2%) |
| 2024 | 20 | 23 / 23 | 14 (60.9%) | 11 (47.8%) | 10 (43.5%) |

The 2024 accuracy gain over long-term VV was 13.0 percentage points. Its paired 95% parent-bootstrap interval was −18.5 to +50.0 points. The gain over SoilGrids was 17.4 points with an interval of −11.1 to +50.0. Eighteen of 23 pairs came from SNOTEL. The sign of the gain varied even among the [13 pairs available every year](results/fixed_pairs.csv). The combined score got 9, 3 and 7 correct in successive summers.

The wider 2024 sample that requires observations in 2024 alone gave 19/32 for the combined method, 16/32 for long-term VV and 17/32 for SoilGrids. For the 124 matched US pairs anywhere inside a 36 km parent, the corresponding counts were 66, 60 and 61. The drying-stage contrast $M-D$ alone gave 72/124 in this wider comparison and 14/23 locally. In the separate 2022 Texas parent, the combined method gave 42/89 locally versus 45/89 for VV. [All scores](results/scores.csv) · [Network checks](results/networks.csv)

## What the satellite actually resolved

Most same-track observations were 12 days apart. The combined score compares observations across many storms. A single continuous drying curve was rarely visible. We found 35 dry-to-wet pair observations in 22 of the 23 pairs. Only seven met the stricter isolation condition. Just three pairs had a wet pass followed by a nearly rain-free interval to the next pass. Those direct drying rates got 1/3 correct. [Pass counts](results/support.csv) · [Consecutive observations](results/transitions.csv)

At radar overpass times, 17 pairs had sufficient simultaneous ISMN coverage to compare wetting and drying responses. The radar and ground measurements agreed on the order of the signed change from recent rain to drying in 13/17 pairs. For the combined response itself, agreement was 7/17. The former measures a change in the signal. It does not establish the order of absolute soil moisture. In the direct interval check, only two drying intervals had complete ground data. [Ground response checks](results/response_validation.csv) · [Individual interval checks](results/event_validation.csv)

Using 1 km precipitation directly gave 15/23 correct. The 10 mm threshold left 14 pairs and got 9 correct versus 11 with the primary rule on the same 14. Five summers gave 13/23. These are sensitivity checks. [Precipitation choices](results/sensitivity.csv) · [Five summers](results/five_summers.csv)

**Decision.** Keep the retained contrast as a simple candidate for independent evaluation. The evidence is too limited to use this order as a validated volumetric correction. A station measures a point, and rainfall, vegetation and snow conditions can vary within a tile. This experiment does not estimate a daily 1 km moisture field in volumetric units.

## Audit

The calculation reproduced the original 2,193 pair-days of the local 2024 comparison. The 695 associated radar pair-pass records were checked using direct UTC time masks. Across the 49 US parents in 2024, 56,906 of 63,504 pixels (89.6%) had sufficient support for all three stages. The private archive holds 148 four-band GeoTIFFs for the three evaluation years. Four earlier parent-years lacked complete stage coverage for the combined score.

[Map coverage](results/coverage.csv) · [Verification](results/checks.csv) · [Previous comparison](../s1_order/README.md)
