function estimate_params_station(cfg, preset, cells, outFolder)
%ESTIMATE_PARAMS_STATION GA parameters per station cell -> <VI>_PARA/ROW_r_COL_c.mat.
%   Replaces a4_prepare_Parameters.m / fun_prepare_Parameters_SIMPLE.m.
%   Cells whose output already exists are skipped (legacy restart behaviour).
%   The saved struct para_all keeps the legacy field names:
%   alpha, wsize, L, maxFit (R^2), InterC.

if nargin < 2 || isempty(preset), preset = cfg.fit.preset; end
if nargin < 3 || isempty(cells), cells = smd.station_cells(cfg); end
if nargin < 4 || isempty(outFolder), outFolder = [cfg.vi '_PARA']; end

outDir = fullfile(cfg.outDir, outFolder);
if ~exist(outDir, 'dir'), mkdir(outDir); end
todo = cells(~arrayfun(@(i) isfile(smd.cell_file(outDir, cells(i,1), cells(i,2))), ...
    (1:size(cells, 1)).'), :);
if isempty(todo), return; end

smC = smd.load_var(fullfile(cfg.dataDir, cfg.files.smCoarse));   % loaded once
viDir = fullfile(cfg.outDir, [cfg.vi '_COA']);
seed = cfg.fit.seed;

series = cell(size(todo, 1), 2);
for i = 1:size(todo, 1)
    series{i, 1} = smd.load_var(smd.cell_file(viDir, todo(i,1), todo(i,2)), 'vi_daily');
    series{i, 2} = squeeze(smC(todo(i,1), todo(i,2), :));
end

if smd.start_pool(cfg.nWorkers)
    parfor i = 1:size(todo, 1)
        fit_one(series(i, :), todo(i, :), preset, seed, outDir);
    end
else
    for i = 1:size(todo, 1)
        fit_one(series(i, :), todo(i, :), preset, seed, outDir);
    end
end
end

function fit_one(s, rc, preset, seed, outDir)
if ~isempty(seed), seed = seed + rc(1) * 1000 + rc(2); end
par = smd.fit_params_ga(double(s{1}(:)), double(s{2}(:)), preset, 'Seed', seed);
para_all = struct('alpha', par.alpha, 'wsize', par.k, 'L', par.L, ...
    'maxFit', par.R2, 'InterC', par.I); %#ok<NASGU>
save(smd.cell_file(outDir, rc(1), rc(2)), 'para_all', '-v7.3');
fprintf('ROW_%d_COL_%d  alpha=%.3f k=%g L=%.3f I=%.3f R2=%.3f %s\n', rc(1), rc(2), ...
    par.alpha, par.k, par.L, par.I, par.R2, par.message);
end
