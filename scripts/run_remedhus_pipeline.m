% RUN_REMEDHUS_PIPELINE  Grid-mode workflow (legacy Analysis/REMEDHUS/Max_Rsquared_test).
%
%   Legacy script                          ->  step here
%   a0_prepare_thetaSM.m                   ->  smd.prepare_theta_s
%   a1_prepare_CoarseSM.m, a2_prepare_VI.m ->  not ported (produce SM_COA_daily.mat,
%                                              NDVI_COA_daily.mat, NDVI_<RES>_daily.mat)
%   a4_prepare_Parameters.m                ->  smd.estimate_params_grid
%   a5_prepare_FineSM.m (disaggregation)   ->  smd.disaggregate_grid
%   a5_prepare_FineSM.m (filtering)        ->  smd.filter_grid
%   b1-b5 (evaluation, figures)            ->  not ported

setup_paths();
res = 'MED';
cnt = '';                            % '', '_CONST' or '_USA'
cfg = smd.config('REMEDHUS', res);
cfg.dataDir = pwd;
cfg.outDir = pwd;
cfg.fit.seed = 1;

smd.prepare_theta_s(cfg);
if isempty(cnt), smd.estimate_params_grid(cfg); end
smd.disaggregate_grid(cfg, cnt);
smd.filter_grid(cfg, cnt);
