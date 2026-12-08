%% EXAMPLE_DISAGGREGATION  Disaggregate one synthetic 0.25-deg cell to 0.05 deg
% Runs in base MATLAB: no toolbox and no external data are needed. With the
% Global Optimization Toolbox the parameters are fitted by GA as in the
% original study; without it a deterministic base-MATLAB search is used
% (smd.fit_params_profile).
%
% The input series are synthetic (smd.synthetic_cell). They show how the
% method works; they are not a validation. For real data see
% scripts/run_usa_pipeline.m and scripts/run_remedhus_pipeline.m.

setup_paths();

%% 1. Synthetic inputs for one coarse cell (5 x 5 fine pixels, 2009-2011)
D = smd.synthetic_cell(5, 21);
days = datetime(2009, 1, 1) + caldays(0:numel(D.smC) - 1);
dProc = days(D.i0:D.i1);                     % processing period 2010-2011

%% 2. Fit alpha, k, L, I on the coarse series (maximum R^2)
tic;
par = smd.fit_params_ga(double(D.viC), double(D.smC), 'simple', 'Seed', 1);
tFit = toc;
fprintf('Parameters (%s, %.1f s): alpha = %.3f, k = %d days, L = %.3f, I = %.3f, R2 = %.3f\n', ...
    par.solver, tFit, par.alpha, par.k, par.L, par.I, par.R2);

%% 3. Disaggregate: legacy behaviour and corrected dVI time step
tic;
smLegacy = smd.disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, par, D.i0, D.i1);
smFixed = smd.disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, par, D.i0, D.i1, ...
    smd.disagg_options('deltaVIIndex', 'corrected'));
fprintf('Disaggregation of 730 days x 25 pixels, two runs: %.2f s\n', toc);

% Mass conservation: the fine-cell mean should equal the coarse SM each day
cellMean = squeeze(mean(smLegacy, [1 2], 'omitnan'));
coarse = double(D.smC(D.i0:D.i1));
ok = ~isnan(coarse) & ~isnan(cellMean);
fprintf('Days with coarse SM: %d; median |cell mean - coarse| = %.1e m3/m3\n', ...
    nnz(ok), median(abs(cellMean(ok) - coarse(ok))));
d = abs(double(smFixed(:)) - double(smLegacy(:)));
fprintf('Legacy vs corrected dVI: median |diff| = %.4f, max |diff| = %.4f m3/m3\n', ...
    median(d, 'omitnan'), max(d, [], 'omitnan'));

%% 4. Figure
figure('Name', 'SM disaggregation example', 'Color', 'w');
t = tiledlayout(2, 2, 'TileSpacing', 'compact');

nexttile([1 2]);
pix = reshape(smLegacy, 25, []).';
plot(dProc, pix, 'Color', [0.75 0.75 0.75]); hold on
plot(dProc, coarse, 'k.', 'MarkerSize', 6);
plot(dProc, cellMean, 'b-', 'LineWidth', 1);
hold off
ylabel('SM (m^3 m^{-3})');
title('Fine pixels (grey), coarse SM (black dots), fine-cell mean (blue)');

okDay = find(any(~isnan(reshape(smLegacy, 25, [])), 1));    % days with output
[~, i] = min(abs(dProc(okDay) - datetime(2011, 7, 1)));
j = okDay(i);                                                  % day closest to 1 Jul 2011
cl = [min(smLegacy(:, :, j), [], 'all') max(smLegacy(:, :, j), [], 'all')];
nexttile;
h = imagesc(smLegacy(:, :, j), cl); h.AlphaData = ~isnan(smLegacy(:, :, j));
axis image off; colorbar;
title(sprintf('Fine SM, %s, legacy (white = no data)', string(dProc(j), 'yyyy-MM-dd')));
nexttile;
h = imagesc(smFixed(:, :, j), cl); h.AlphaData = ~isnan(smFixed(:, :, j));
axis image off; colorbar;
title('Same day, corrected dVI step');
title(t, 'Synthetic example: 0.25 deg to 0.05 deg');
