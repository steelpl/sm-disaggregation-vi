function refine_params_station(cfg)
%REFINE_PARAMS_STATION Refit poorly fitted cells with the 'minus' GA preset.
%   Replaces a4_prepare_Parameters_MINUS.m / fun_prepare_Parameters_MINUS.m:
%   cells with R^2 < cfg.fit.refineBelowR2 are refitted and the result is saved
%   to <VI>_PARA_MINUS only when it improves R^2 (as in the legacy code).
%   Difference: the legacy script selected cells from column 21 of Dataset_all in
%   Results_MED.mat (validation output); here the stored GA R^2 (maxFit) is used.

paraDir = fullfile(cfg.outDir, [cfg.vi '_PARA']);
cells = smd.station_cells(cfg);
r2 = nan(size(cells, 1), 1);
for i = 1:size(cells, 1)
    f = smd.cell_file(paraDir, cells(i,1), cells(i,2));
    if isfile(f), r2(i) = smd.load_var(f, 'para_all').maxFit; end
end
poor = cells(r2 < cfg.fit.refineBelowR2, :);
if isempty(poor), return; end

tmpFolder = [cfg.vi '_PARA_MINUS_tmp'];
smd.estimate_params_station(cfg, cfg.fit.refinePreset, poor, tmpFolder);

outDir = fullfile(cfg.outDir, [cfg.vi '_PARA_MINUS']);
if ~exist(outDir, 'dir'), mkdir(outDir); end
for i = 1:size(poor, 1)
    fNew = smd.cell_file(fullfile(cfg.outDir, tmpFolder), poor(i,1), poor(i,2));
    para_all = smd.load_var(fNew, 'para_all');
    old = smd.load_var(smd.cell_file(paraDir, poor(i,1), poor(i,2)), 'para_all');
    if para_all.maxFit > old.maxFit
        save(smd.cell_file(outDir, poor(i,1), poor(i,2)), 'para_all', '-v7.3');
    end
end
rmdir(fullfile(cfg.outDir, tmpFolder), 's');
end
