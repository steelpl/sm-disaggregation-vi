# Legacy-to-new code map

`legacy/` is an exact snapshot of `01.Research/2016/01.SM_disaggregation_IEEE/Analysis`
(345 MATLAB files, 2016-2017). Line endings are kept as CRLF, and the folder is
excluded from git text normalisation.

## Which legacy code is the final version

| Folder | Period | Role |
|--------|--------|------|
| `AUS/` | Jun 2016 | First version (VTCI and VI, Australia) |
| `USA/` | Jun 2016 - Feb 2017 | Development (VTCI, LST, many variants). `OLD_Codes/` = superseded |
| `USA_NEW/` | Jan - Jun 2017 | **Final station-mode pipeline (CONUS, ISMN stations)** |
| `REMEDHUS/Max_Rsquared_test/` | Jan - Jul 2017 | **Final grid-mode pipeline (REMEDHUS, Spain)** |
| `REMEDHUS/Max_Rsquared_0, _1, _test2`, `Old_results/` | Jan 2017 | Earlier REMEDHUS iterations |

Of the 345 files, 273 have unique content. The rest are byte-identical copies.

## Station mode (USA_NEW)

| Legacy | New |
|--------|-----|
| `a0_prepare_thetaSM.m` | `smd.prepare_theta_s`, `smd.crop_theta_s` |
| `a2_prepare_VI.m`, `fun_prepare_VI.m` | `smd.prepare_vi_station`, `smd.vi_dates`, `smd.modis_vi_qc`, `smd.obs_time_fill`, `smd.vi_to_daily` |
| `a3_Read_ISMN.m` | not ported |
| `a4_prepare_Parameters.m`, `fun_prepare_Parameters*.m` | `smd.estimate_params_station` |
| `fun_opt_K*.m`, `fun_opt_K_R2_1*.m` | `smd.fit_params_ga`, `smd.ga_preset`, `smd.r2_legacy` |
| `fun_waSM.m`, local `weightedavg` | `smd.weighted_avg` |
| `a4_prepare_Parameters_MINUS.m` | `smd.refine_params_station` |
| `a5_prepare_FineSM.m`, `fun_prepare_FineSM.m` | `smd.disaggregate_station`, `smd.disaggregate_cell`, `smd.bias_correct`, `smd.ci_halfwidth` |
| `a6_prepare_FineSMConst.m`, `fun_prepare_FineSMConst.m` | `smd.disaggregate_station(cfg,'const',smd.const_params(...))` |
| `b1`-`b5`, `d_explotting_new.m` | not ported (outputs keep the legacy names, so these still run) |
| `FUN_GenDateList` (not in the folder) | `smd.day_index`, datetime arithmetic |

## Grid mode (REMEDHUS/Max_Rsquared_test)

| Legacy | New |
|--------|-----|
| `a0_prepare_thetaSM.m` | `smd.prepare_theta_s` |
| `a1_prepare_CoarseSM.m`, `a2_prepare_VI.m`, `a2_prepare_DOY.m`, `c1_prepare_RAIN_CHIRPS.m` | not ported |
| `a4_prepare_Parameters.m`, `fun_opt_K_R2_1.m` | `smd.estimate_params_grid` (preset `remedhus`) |
| `a5_prepare_FineSM.m` (part 1) | `smd.disaggregate_grid` |
| `a5_prepare_FineSM.m` (filtering) | `smd.filter_grid` |
| `a6_smooth_FineSMJoints.m`, `b1`-`b5`, `plotting_Map.m` | not ported |

## Output compatibility

The new steps write the same folders, file names and variable names as the
legacy scripts (`NDVI_<RES>/ROW_r_COL_c.mat:vi_daily`,
`NDVI_PARA/...:para_all`, `SM_<RES>_NDVI/...:sm_disaggregated`, `THETA_S_<RES>.mat:maxSM_all`,
`opt_*_all.mat`, `SM_<RES>_daily_ORI*.mat:sm_fine_ORI`). Legacy evaluation and
plotting scripts can therefore read the new outputs unchanged.
