# Known issues in the legacy code

Found while porting `legacy/USA_NEW` and `legacy/REMEDHUS/Max_Rsquared_test`.
By default the optimised code keeps the legacy behaviour so that the
2016-2017 results can be reproduced. Where a fix is available it is an option.

| # | Issue | Affects results? | Default here | Option |
|---|-------|------------------|--------------|--------|
| 1 | Wrong time index for dVI | Yes, likely material | legacy | `cfg.disagg.deltaVIIndex = 'corrected'` |
| 2 | Scalar saturation bound from one pixel | Yes, in clipping | legacy | `cfg.disagg.maxSMMode = 'cellmax'` |
| 3 | R^2 terms use different samples | Minor | legacy | none |
| 4 | Bicubic up-sampling of theta_s can overshoot | Minor | legacy | none |
| 5 | NaN parameters crash the run | No (robustness) | fixed | none |
| 6 | Non-integer median window (CONST run) | Possible crash | fixed (rounded) | none |
| 7 | GA runs not reproducible | Reproducibility | unseeded unless set | `cfg.fit.seed` |
| 8 | Refit selection criterion | Workflow | changed, see below | none |
| 9 | GA stops short of the R^2 maximum | Parameters, then fine SM | GA (as in the study) | `'Solver', 'profile'` in `smd.fit_params_ga` |

## 1. dVI is taken at the loop counter, not at the processed day

In `fun_prepare_FineSM.m` (and every REMEDHUS and USA variant):

```matlab
for com_date = startDate_pro_idx-opt_k:endDate_pro_idx      % index into 2009-2011 series
    tempvi = vi_fine(:,:,com_date);                          % uses com_date
    ...
    delta_VI = vi_fine(row,col, t) - vi_fine(row,col, t-1);  % uses t = 1, 2, 3, ...
```

`vi_fine` covers the whole 2009-2011 series, as `com_date` does. `t` restarts at 1
on the first warm-up day. So the VI change comes from `startDate_pro_idx - opt_k - 1`
days earlier, or 365 - k days for a run that starts on 1 Jan 2010. That puts it
in 2009 for most of 2010. The VI-driven increment in the update equation is
therefore not in step with the coarse SM it adjusts.

This departs from Kim et al. (2017, IEEE GRSL, doi:10.1109/LGRS.2017.2725945).
There the differenced form relates the change in the weighted SM mean on day t
to the NDVI change on day t. The `'corrected'` option implements that form.

Recommendation: rerun the validation with `deltaVIIndex = 'corrected'` and
compare the metrics before reusing the results or the method.

## 2. Saturation bound in the bias correction is one pixel's value

`maxSM = maxSM_all_temp(row, col)` is set inside the pixel loop. The bias-correction
block after the loop then uses the last value as a scalar, which is the theta_s
of the bottom-right fine pixel. All pixels are clipped against that value. If
that pixel is NaN (for example water), there is no upper clipping at all. The
`'cellmax'` option uses the maximum theta_s in the cell instead. A
pixel-specific bound would also change the mean-matching logic (`a2`), so that
change belongs to a method revision, not a port. The paper describes only an
additive shift to the coarse mean and mentions no saturation constraint.

## 3. R^2 in the GA cost

`SST` sums over all non-NaN weighted-average SM values. `SSR` sums only over
days where both the weighted average and `L*VI + I` are valid. When VI has gaps
that SM does not, SST is too large and R^2 is inflated. After smoothing and
interpolation the daily VI is normally gap-free, so the effect should be small.

## 4. theta_s up-sampling

`imresize` defaults to bicubic, which can return values slightly outside the
range of the source field. `nearest` or `bilinear` would keep the range.

## 5. NaN parameters

With `opt_k = NaN`, the legacy code fails on `NaN(noCells,noCells,noSteps+opt_k)`.
The parfor run then stops. Here the cell falls back to VI-proportional
distribution for the whole period.

## 6. CONST run window length

`median` of an even number of integer windows can be x.5, which the legacy code
would then use as an array index. It is rounded here.

## 7. Reproducibility of GA

`ga` was run without a fixed RNG state, so the original parameters cannot be
regenerated exactly. Keep the original `NDVI_PARA/*.mat` files if they still
exist. Set `cfg.fit.seed` for new runs (each cell gets seed + offset).

## 8. Refit of poorly fitted cells (`_MINUS`)

`a4_prepare_Parameters_MINUS.m` selected cells with column 21 of `Dataset_all`
(`Results_MED.mat`) below 0.15. That column is assumed to be the GA R^2
(`maxFit`), since columns 19, 20 and 22 hold alpha, k and L. The port reads
`maxFit` directly from `NDVI_PARA`, so the validation step is not needed first.
Check this assumption against `b1_reading_results.m` if the refit matters.

## 9. GA does not reliably reach the R^2 maximum

On ten synthetic cells with a known relation (decay 0.97, slope 1/3), the GA
with the legacy settings (`simple` preset, default population and stopping
rules) ended at R^2 0.895 to 0.976. The deterministic profile search
(`smd.fit_params_profile`) reached 0.974 to 0.992 in every case. The GA slopes
(0.20 to 0.29) were also further from the true value than the profile slopes
(0.33 to 0.35). The fine SM from the two parameter sets differed by
0.015 to 0.021 m3/m3 RMS. The update equation multiplies the VI change by
roughly the sum of the weights, so the output is sensitive to the parameters.

This has not been checked on the real data. If the original `NDVI_PARA` files
exist, compare their `maxFit` with a profile fit of the same cells.

## Behaviour worth knowing (not bugs)

* The model step runs only when the coarse SM exists exactly k days earlier
  (`firstSM_coarse`). With about 25% retrieval gaps, about a quarter of the days
  fall back to VI-proportional distribution.
* The CI half-width threshold (0.2 m3/m3 on the k-day mean) is wide, so it
  rarely triggers.
* Legacy paths use `\` and run only on Windows. The port uses `fullfile`.
