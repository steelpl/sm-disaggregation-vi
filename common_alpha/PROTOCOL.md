# Single-coefficient transfer experiment

This plan precedes estimation of the new coefficient and evaluation of its predictions. [Earlier transfer](../m2_transfer/README.md) and [storm results](../event_depth/README.md) informed the question. The test data are held out of parameter estimation but have appeared in previous reports.

## Primary rule

Let $C_t$ be the feasible AM PGMN-filled SMAP target. Postprocess the archived M1 state driven by 1 km MRMS once, without changing subsequent WBM states.

$$
\widehat\theta_{it}=C_t+\alpha\left(x_{it}^{M1}-\overline x_t^{M1}\right),\qquad 0\le\alpha\le1 .
$$

The overbar covers all 1,296 equal-area pixels. On feasible dates this convex combination preserves the mean, retains physical bounds and cannot reverse the M1 ordering. The interval limits the experiment to attenuation. Record the unconstrained slope. An endpoint fit is a result. Do not replace it with an interior value.

Fit one slope in the Texas TxSON parent 101218 using June through September 2022, 11 UTC MRMS, morning moisture levels and the [Texas matches](../texas_m1/METHODS.md). Average stations per pixel. Centre observations $Y$ and M1 predictions $X$ separately over reporting pixels in each 9 km tile-day with at least two pixels. Require 60 such days per tile. Minimise mean squared contrast error with equal pixels within a day, days within a tile and tiles within the parent. Use $\alpha=\mathrm{clip}(E[XY]/E[X^2],0,1)$. Freeze the estimate for every map, target, network and year.

## External test

- Use the non-Texas June to September 2023 and 2024 [transfer archive](../m2_transfer/METHODS.md). No non-Texas observations enter the primary coefficient. Use complete maps and the previously defined supplemental maps together for the primary sample. All sampled pixels have soil coverage.
- Primary target is daily 1 km moisture level contrast within a 9 km tile with at least two reporting pixels on at least 60 days per tile-summer. Average over pixels, days, tiles, summers and finally 36 km parents with equal weights at each step. The stricter three-pixel screen has limited geographic coverage. Show this, complete maps, individual years, networks, removal of parent 89184, omission of each parent and contrasts across the full parent as checks.
- Secondary targets use consecutive-day changes, the previous summer's anomaly reference with the common model calendar and [daily changes around isolated storms](../event_depth/METHODS.md) on shared tile clocks. Use identical windows for all methods. Also check point errors retaining the parent signal.
- Compare with M1, M2 at the same 1 km forcing, and uniform allocation. Report MSE reductions with 5,000 paired draws of entire test parents and pointwise 95% percentile limits. Also resample 30-day blocks in the training summer and test summers to assess sensitivity. A recommendation for transfer requires gains against M1 and uniform on the primary target, with both lower bounds above zero. Inspect M2 comparison and geographic stability.
- Sensitivity only. Repeat with a single common slope estimated on the other non-Texas networks in 2021 and 2022, excluding the entire network under evaluation. Keep the same summer level target and weighting. Report a fixed half-amplitude benchmark. Neither diagnostic replaces the Texas rule. Do not tune on 2023 or 2024 observations.

Keep daily 1 km maps, sensor records and intermediate arrays on the research drive. Publish only scripts, documentation, aggregate diagnostics and the summary figure.
