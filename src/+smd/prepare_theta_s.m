function thetaS = prepare_theta_s(cfg)
%PREPARE_THETA_S Saturated SM on the target grid -> THETA_S_<RES>.mat (maxSM_all).
%   Replaces a0_prepare_thetaSM.m.
theta = smd.load_var(fullfile(cfg.dataDir, cfg.files.thetaSGlobal), 'theta_s');
maxSM_all = smd.crop_theta_s(theta, cfg); %#ok<NASGU>
f = fullfile(cfg.outDir, ['THETA_S_' cfg.res '.mat']);
save(f, 'maxSM_all', '-v7.3');
thetaS = maxSM_all;
end
