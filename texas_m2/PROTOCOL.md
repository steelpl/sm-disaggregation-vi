# Texas M2 test plan

Set before scoring M2. M1 results and previous experiments on TxSON are known. This is a paired follow-up on the same Texas sample. There is no new geographic holdout.

## One parameter

Use the M1 production loss curve, bounds, uniform starting state, daily correction to the PGMN-filled SMAP AM mean and MRMS 24 h totals ending at 11 UTC. Change only the response depth in $P_i/Z_i$. Use the same depth map at both rain resolutions, 9 and 1 km. Reproduce fixed $Z_0=200$ mm for each as a matched control.

Let $F_i$ be SoilGrids volumetric retention at 33 kPa, 0 to 5 cm, remapped to the 1,296 equal-area cells. Keep the M1 porosity $\phi$ constant. Define $D_i=\phi-F_i$ and set

$$
1/Z_i = (1/Z_0) D_i/\overline D .
$$

The motivation is a fixed infiltrated pulse divided by an initial pore deficit under a sharp front approximation ([HEC-RAS reference manual, Green-Ampt](https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%20Hydraulic%20Reference%20Manual-v6.4.1.pdf#page=172)). The use of a static reference water content and the transfer to WBM effective depth are assumptions of this experiment. No infiltration parameters, initial storm moisture or measured depths are inferred. Mean reciprocal depth stays fixed, preserving the spatial mean of the linear rain increment for uniform rainfall before clipping. No parameter uses station measurements.

## Primary question

On matched ISMN TxSON observations from 1 January to 7 November 2022 after 2021 spin-up, does the depth map improve **spatial contrasts within 9 km tiles** at each rainfall resolution? Use the [M1 scoring rules](../texas_m1/METHODS.md). Report $1-\mathrm{MSE}_{M2}/\mathrm{MSE}_{M1}$ and paired 95% percentile intervals from 5,000 circular 30-day block draws. Show parent-wide contrasts and skill against a spatially uniform allocation as well. Check for positive local skill relative to both controls. Treat an interval spanning zero as inconclusive. Report the two rain treatments separately.

## Diagnostics

- Use the post-WBM-fit period from 1 June, 7- and 60-day blocks, the 00 UTC forcing, omitted tiles, native SMAP and filled days, and exclusion of the two rebuilt rain totals.
- Check daily changes, wet days (parent rain above 5 mm), departures from 2021 means and station metrics. Separate the alignment of the M2 increment with the M1 residual from the size of that increment.
- Repeat with half and reversed reciprocal-depth contrasts and with depth derived from 9 km mean deficits. These are sensitivity checks, with no selection based on the test observations.
- Check that each matched fixed-depth trajectory reproduces M1. Check the full grid mean and bounds, the equations and the daily spatial errors by separate calculations.
