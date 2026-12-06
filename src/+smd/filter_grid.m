function F = filter_grid(cfg, cnt)
%FILTER_GRID Mask and spatially filter grid-mode fine SM (legacy post-processing).
%   Replaces the 'Filtering disaggregated SM images' block of
%   REMEDHUS/Max_Rsquared_test/a5_prepare_FineSM.m: pixels with ESA CCI
%   topographic complexity or wetland fraction > 10 are masked, then four
%   filters are applied to every day and saved with the legacy names:
%     GNE  imguidedfilter (default)          GBI  imguidedfilter, 2x2 neighbourhood
%     BOX  2x2 average                       TEST disk, radius 1
%   Optimisation: arrays are pre-allocated (legacy grew them day by day).

if nargin < 2, cnt = ''; end
ratio = round(cfg.cellSizeCoarse / cfg.cellSize);
sm = smd.load_var(fullfile(cfg.outDir, ['SM_' cfg.res '_daily_ORI' cnt '.mat']), 'sm_fine_ORI');

d = cfg.cellSizeCoarse;
rows = round((90 - cfg.latLim(2)) / d) + 1 : round((90 - cfg.latLim(1)) / d);
cols = round((180 + cfg.lonLim(1)) / d) + 1 : round((180 + cfg.lonLim(2)) / d);
tc = smd.load_var(fullfile(cfg.dataDir, 'ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'), 'tc');
wf = smd.load_var(fullfile(cfg.dataDir, 'ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'), 'wf');
mask = imresize(tc(rows, cols), ratio, 'nearest') > 10 | ...
       imresize(wf(rows, cols), ratio, 'nearest') > 10;

hBox = fspecial('average', 2);
hDisk = fspecial('disk', 1);
F.GNE = nan(size(sm), 'like', sm);
F.GBI = F.GNE; F.BOX = F.GNE; F.TEST = F.GNE;
for i = 1:size(sm, 3)
    s = sm(:, :, i);
    s(mask) = NaN;
    F.GNE(:, :, i) = imguidedfilter(s);
    F.GBI(:, :, i) = imguidedfilter(s, 'NeighborhoodSize', [2 2]);
    F.BOX(:, :, i) = imfilter(s, hBox);
    F.TEST(:, :, i) = imfilter(s, hDisk);
end

for name = {'GNE', 'GBI', 'BOX', 'TEST'}
    v.(['sm_fine_' name{1}]) = F.(name{1});
    save(fullfile(cfg.outDir, ['SM_' cfg.res '_daily_' name{1} cnt '.mat']), ...
        '-struct', 'v', ['sm_fine_' name{1}], '-v7.3');
    v = struct();
end
end
