function sm_fine_ORI = disaggregate_grid(cfg, cnt)
%DISAGGREGATE_GRID Fine SM over the whole coarse grid (grid mode).
%   sm = smd.disaggregate_grid(cfg)            cell-wise parameters (opt_*_all.mat)
%   sm = smd.disaggregate_grid(cfg, '_CONST')  medians of Results_REMEDHUS_<RES>.mat
%   sm = smd.disaggregate_grid(cfg, '_USA')    medians of Results_MED_USA.mat
%   Replaces the first part of REMEDHUS/Max_Rsquared_test/a5_prepare_FineSM.m and
%   saves SM_<RES>_daily_ORI<cnt>.mat (variable sm_fine_ORI).

if nargin < 2, cnt = ''; end
n = cfg.nSub;
[i0, i1] = smd.day_index(cfg);

smC = smd.load_var(fullfile(cfg.dataDir, cfg.files.smCoarse));
viC = smd.load_var(fullfile(cfg.dataDir, cfg.files.viCoarseGrid));
viF = smd.load_var(fullfile(cfg.dataDir, sprintf(cfg.files.viFineGrid, cfg.res)));
thetaS = smd.load_var(fullfile(cfg.outDir, ['THETA_S_' cfg.res '.mat']), 'maxSM_all');
[nr, nc, ~] = size(smC);

switch cnt
    case ''
        A = smd.load_var(fullfile(cfg.outDir, 'opt_decay_all.mat'));
        K = smd.load_var(fullfile(cfg.outDir, 'opt_k_all.mat'));
        Lc = smd.load_var(fullfile(cfg.outDir, 'LP_coarse_all.mat'));
    case '_CONST'
        cp = smd.const_params(fullfile(cfg.dataDir, ['Results_REMEDHUS_' cfg.res '.mat']));
    case '_USA'
        cp = smd.const_params(fullfile(cfg.dataDir, 'Results_MED_USA.mat'));
    otherwise
        error('smd:disaggregate_grid:cnt', 'Unknown parameter source "%s".', cnt);
end

nCells = nr * nc;
blocks = cell(nCells, 1);
args = cell(nCells, 5);
for j = 1:nCells
    [r, c] = ind2sub([nr nc], j);
    rr = (r-1)*n+1 : r*n;  cc = (c-1)*n+1 : c*n;
    if isempty(cnt)
        par = struct('alpha', double(A(r, c)), 'k', double(K(r, c)), 'L', double(Lc(r, c)));
    else
        par = cp;
    end
    args(j, :) = {squeeze(smC(r, c, :)), squeeze(viC(r, c, :)), viF(rr, cc, :), ...
        thetaS(rr, cc), par};
end
clear viF

opts = cfg.disagg;
if smd.start_pool(cfg.nWorkers)
    parfor j = 1:nCells
        blocks{j} = smd.disaggregate_cell(args{j, :}, i0, i1, opts);
    end
else
    for j = 1:nCells
        blocks{j} = smd.disaggregate_cell(args{j, :}, i0, i1, opts);
    end
end

sm_fine_ORI = nan(nr*n, nc*n, i1 - i0 + 1, 'single');
for j = 1:nCells
    [r, c] = ind2sub([nr nc], j);
    sm_fine_ORI((r-1)*n+1 : r*n, (c-1)*n+1 : c*n, :) = blocks{j};
end
save(fullfile(cfg.outDir, ['SM_' cfg.res '_daily_ORI' cnt '.mat']), 'sm_fine_ORI', '-v7.3');
end
