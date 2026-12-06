function disaggregate_station(cfg, mode, constPar)
%DISAGGREGATE_STATION Fine SM for every station cell -> SM_<RES>_<VI>[_CONST]/ROW_r_COL_c.mat.
%   smd.disaggregate_station(cfg)                       cell-wise GA parameters
%   smd.disaggregate_station(cfg, 'const', par)         one parameter set for all cells
%   Replaces a5_prepare_FineSM.m / fun_prepare_FineSM.m and
%   a6_prepare_FineSMConst.m / fun_prepare_FineSMConst.m.
%
%   Optimisation vs legacy: SM_COA_daily.mat and THETA_S_<RES>.mat are loaded
%   once (legacy: inside every parfor iteration) and the per-pixel loops are
%   vectorised (smd.disaggregate_cell). Output variable sm_disaggregated (single).

if nargin < 2 || isempty(mode), mode = 'cell'; end
isConst = strcmpi(mode, 'const');

n = cfg.nSub;
[i0, i1] = smd.day_index(cfg);
cells = smd.station_cells(cfg);

smC = smd.load_var(fullfile(cfg.dataDir, cfg.files.smCoarse));
thetaS = smd.load_var(fullfile(cfg.outDir, ['THETA_S_' cfg.res '.mat']), 'maxSM_all');

viCDir = fullfile(cfg.outDir, [cfg.vi '_COA']);
viFDir = fullfile(cfg.outDir, [cfg.vi '_' cfg.res]);
paraDir = fullfile(cfg.outDir, [cfg.vi '_PARA']);
outFolder = ['SM_' cfg.res '_' cfg.vi];
if isConst, outFolder = [outFolder '_CONST']; end
outDir = fullfile(cfg.outDir, outFolder);
if ~exist(outDir, 'dir'), mkdir(outDir); end

nC = size(cells, 1);
smSeries = cell(nC, 1);
thetaCell = cell(nC, 1);
for i = 1:nC
    r = cells(i, 1); c = cells(i, 2);
    smSeries{i} = squeeze(smC(r, c, :));
    thetaCell{i} = thetaS((r-1)*n+1 : r*n, (c-1)*n+1 : c*n);
end
clear smC thetaS

opts = cfg.disagg;
if ~isConst, constPar = []; end
if smd.start_pool(cfg.nWorkers)
    parfor i = 1:nC
        run_one(cells(i, :), smSeries{i}, thetaCell{i}, viCDir, viFDir, paraDir, ...
            outDir, constPar, i0, i1, opts);
    end
else
    for i = 1:nC
        run_one(cells(i, :), smSeries{i}, thetaCell{i}, viCDir, viFDir, paraDir, ...
            outDir, constPar, i0, i1, opts);
    end
end
end

function run_one(rc, smc, thetaS, viCDir, viFDir, paraDir, outDir, constPar, i0, i1, opts)
tStart = tic;
viC = smd.load_var(smd.cell_file(viCDir, rc(1), rc(2)), 'vi_daily');
viF = smd.load_var(smd.cell_file(viFDir, rc(1), rc(2)), 'vi_daily');
if isempty(constPar)
    pa = smd.load_var(smd.cell_file(paraDir, rc(1), rc(2)), 'para_all');
    par = struct('alpha', pa.alpha, 'k', pa.wsize, 'L', pa.L);
else
    par = constPar;
end
sm_disaggregated = smd.disaggregate_cell(smc, viC(:), viF, thetaS, par, i0, i1, opts); %#ok<NASGU>
save(smd.cell_file(outDir, rc(1), rc(2)), 'sm_disaggregated', '-v7.3');
fprintf('ROW_%d_COL_%d done in %.1f s\n', rc(1), rc(2), toc(tStart));
end
