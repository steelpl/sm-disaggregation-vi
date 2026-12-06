% RUN_USA_PIPELINE  Station-mode workflow (legacy Analysis/USA_NEW, 2017).
%
%   Legacy script                       ->  step here
%   a0_prepare_thetaSM.m                ->  smd.prepare_theta_s
%   a2_prepare_VI.m (COA, MED, FINE)    ->  smd.prepare_vi_station
%   a3_Read_ISMN.m                      ->  not ported (run legacy script)
%   a4_prepare_Parameters.m             ->  smd.estimate_params_station
%   a4_prepare_Parameters_MINUS.m       ->  smd.refine_params_station
%   a5_prepare_FineSM.m                 ->  smd.disaggregate_station(cfg)
%   a6_prepare_FineSMConst.m            ->  smd.disaggregate_station(cfg,'const',par)
%   b1-b5 (evaluation, figures)         ->  not ported (outputs keep legacy names)
%
% Run from the folder that holds the legacy inputs, or set cfg.dataDir/outDir.
% Third-party dependency: smoothn.m (File Exchange #25634) for the VI step.

setup_paths();
res = 'MED';                         % 'MED' or 'FINE'
cfg = smd.config('USA', res);
cfg.dataDir = pwd;
cfg.outDir = pwd;
cfg.nWorkers = [];                   % [] default pool, 0 serial
cfg.fit.seed = 1;                    % reproducible GA runs ([] = legacy, unseeded)
cfg.disagg.deltaVIIndex = 'legacy';  % 'corrected' fixes KNOWN_ISSUES #1

steps = struct('thetaS', true, 'vi', true, 'params', true, 'refine', false, ...
    'disagg', true, 'const', false);

if steps.thetaS, smd.prepare_theta_s(cfg); end

if steps.vi
    for r = unique({'COA', res}, 'stable')
        c = smd.config('USA', r{1});
        c.dataDir = cfg.dataDir; c.outDir = cfg.outDir; c.nWorkers = cfg.nWorkers;
        smd.prepare_vi_station(c);
    end
end

if steps.params, smd.estimate_params_station(cfg); end
if steps.refine, smd.refine_params_station(cfg); end
if steps.disagg, smd.disaggregate_station(cfg); end

if steps.const
    par = smd.const_params(fullfile(cfg.dataDir, ['Results_' res '.mat']));
    smd.disaggregate_station(cfg, 'const', par);
end
