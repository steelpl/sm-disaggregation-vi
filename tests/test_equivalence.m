function tests = test_equivalence
%TEST_EQUIVALENCE Optimised functions vs verbatim legacy code (tests/legacy_ref).
%   Run with tests/run_tests.m. Requires Statistics and Machine Learning,
%   Image Processing and Global Optimization toolboxes (as the legacy code).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'src'), fullfile(root, 'tests'), fullfile(root, 'tests', 'legacy_ref'), ...
    fullfile(root, 'external'));
tc.TestData.ws = warning;
end

function teardownOnce(tc)
warning(tc.TestData.ws);
end

%% Weighted average and GA cost
function test_weighted_avg(tc)
rng(2);
sm = 0.2 + 0.1*rand(1095, 1);
sm(rand(1095, 1) < 0.3) = NaN;
sm(400:460) = NaN;                         % window with no data
for alpha = [0 0.5 0.9 0.98 1]
    for k = [2 7 30 120 365]
        a = legacy_weightedavg(sm, alpha, k);
        b = smd.weighted_avg(sm, alpha, k);
        verifyEqual(tc, isnan(b), isnan(a), sprintf('NaN pattern alpha=%g k=%d', alpha, k));
        ok = ~isnan(a);
        verifyEqual(tc, b(ok), a(ok), 'AbsTol', 1e-12, sprintf('alpha=%g k=%d', alpha, k));
    end
end
end

function test_ga_cost(tc)
rng(3);
vi = 0.4 + 0.2*rand(1095, 1);
sm = 0.2 + 0.1*rand(1095, 1);
sm(rand(1095, 1) < 0.3) = NaN;
for i = 1:50
    x = [rand, randi([2 365]), rand - 0.5, 2*rand - 1];
    a = legacy_cost_r2(x, vi, sm);
    b = -smd.r2_legacy(smd.weighted_avg(sm, x(1), x(2)), x(3)*vi + x(4));
    verifyEqual(tc, b, a, 'RelTol', 1e-10);
end
end

function test_ga_fit_runs(tc)
D = make_synthetic(5, 11);
par = smd.fit_params_ga(double(D.viC), double(D.smC), 'simple', 'Seed', 1);
verifyEmpty(tc, par.message);
verifyGreaterThanOrEqual(tc, par.k, 2);
verifyLessThanOrEqual(tc, par.k, 365);
verifyEqual(tc, par.k, round(par.k));
% The returned R2 must equal the legacy cost at the optimum
verifyEqual(tc, par.R2, -legacy_cost_r2([par.alpha par.k par.L par.I], ...
    double(D.viC), double(D.smC)), 'RelTol', 1e-10);
parM = smd.fit_params_ga(double(D.viC), double(D.smC), 'minus', 'Seed', 1);
verifyEmpty(tc, parM.message);
verifyEqual(tc, parM.alpha*1000, round(parM.alpha*1000), 'AbsTol', 1e-9);
end

%% Small helpers
function test_ci_halfwidth(tc)
rng(4);
for i = 1:200
    x = single(0.2 + 0.1*rand(randi([1 60]), 1));
    x(rand(size(x)) < 0.3) = NaN;
    [~, ~, ci] = ttest(x);
    a = (ci(2) - ci(1))/2;
    b = smd.ci_halfwidth(x);
    verifyEqual(tc, isnan(b), isnan(a));
    % ttest and the closed form differ by at most a few single-precision ulps
    if ~isnan(a), verifyEqual(tc, double(b), double(a), 'RelTol', 1e-5); end
end
end

function test_vi_qc(tc)
rng(5);
qa = uint16(randi([0 65535], 40, 30));
a = legacy_vi_qc(qa, 40, 30);
b = smd.modis_vi_qc(qa);
verifyEqual(tc, b, logical(a));
end

function test_obs_time(tc)
rng(6);
for i = 1:20
    x = 7.3e5 + (1:200).' + 0.1*rand(200, 1);
    x(rand(200, 1) < 0.3) = NaN;
    if rand < 0.5, x(1) = NaN; end
    if rand < 0.5, x(end) = NaN; end
    a = legacy_obs_time(x, 20090101);
    b = smd.obs_time_fill(x, datenum(2009, 1, 1));
    verifyEqual(tc, b, a);
end
end

function test_theta_crop(tc)
rng(7);
theta = 0.3 + 0.2*rand(1000, 400);          % top-left part of a global 0.05-deg grid
for res = {'COA', 'MED', 'FINE'}
    cfg = smd.config('REMEDHUS', res{1});
    cfg.lonLim = [-170.00 -169.25];          % keep the domain inside the small array
    s = 0.05 / cfg.cellSize;
    rows = (90 - cfg.latLim(2))/cfg.cellSize + 1 : (90 - cfg.latLim(1))/cfg.cellSize;
    cols = (180 + cfg.lonLim(1))/cfg.cellSize + 1 : (180 + cfg.lonLim(2))/cfg.cellSize;
    big = imresize(theta, s);                % legacy: resize the whole field, then crop
    a = big(round(rows), round(cols));
    b = smd.crop_theta_s(theta, cfg);
    verifyEqual(tc, b, a, 'AbsTol', 1e-12, res{1});
end
end

%% VI smoothing / interpolation (needs smoothn on the path)
function test_vi_to_daily(tc)
% Both implementations call smoothn identically; what differs is the guided
% filter loop, cropping and the vectorised interpolation. If the real smoothn
% (external/smoothn.m) is not on the path, a stub is used so that these
% changes are still tested.
if exist('smoothn', 'file') ~= 2
    stub = fullfile(fileparts(mfilename('fullpath')), 'stub');
    addpath(stub);
    setappdata(0, 'smd_allow_stub', true);
    tc.addTeardown(@() rmpath(stub));
    tc.addTeardown(@() rmappdata(0, 'smd_allow_stub'));
    fprintf('  smoothn not installed: using tests/stub/smoothn.m\n');
end
rng(8);
n = 5; w = 5*n; nD = 69;
tVI = datenum(2009, 1, 1) + (0:nD-1).'*16 + 7.5;
vi16 = single(0.4 + 0.2*sin(2*pi*(1:nD)/23));
vi16 = repmat(reshape(vi16, 1, 1, nD), w, w) + single(0.05*rand(w, w, nD));
vi16(rand(size(vi16)) < 0.1) = NaN;
tDay = datenum(2009, 1, 1) + (0:1094).' + 0.4;
tDay(end) = NaN;
ws = warning;
a = legacy_vi_to_daily(vi16, tVI, tDay, n);
warning(ws);
b = smd.vi_to_daily(vi16, tVI, tDay, 2*n);
verifyEqual(tc, isnan(b), isnan(a));
verifyEqual(tc, b(~isnan(a)), a(~isnan(a)), 'AbsTol', 1e-6);
end

%% Disaggregation core
function test_disaggregate_med(tc)
check_disagg(tc, 5, 21, struct('alpha', 0.95, 'k', 30, 'L', 0.3));
end

function test_disaggregate_med_longwindow(tc)
check_disagg(tc, 5, 22, struct('alpha', 0.98, 'k', 200, 'L', 0.15));
end

function test_disaggregate_med_shortwindow(tc)
check_disagg(tc, 5, 23, struct('alpha', 0.6, 'k', 2, 'L', 0.5));
end

function test_disaggregate_fine(tc)
check_disagg(tc, 25, 24, struct('alpha', 0.9, 'k', 60, 'L', 0.25));
end

function check_disagg(tc, n, seed, par)
D = make_synthetic(n, seed);
a = legacy_disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, par.alpha, par.k, par.L, D.i0, D.i1);
b = smd.disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, par, D.i0, D.i1);
verifySize(tc, b, size(a));
verifyClass(tc, b, class(a));
nanA = isnan(a); nanB = isnan(b);
both = ~nanA & ~nanB;
d = abs(double(a(both)) - double(b(both)));
fracNaN = mean(nanA(:) ~= nanB(:));
frac1e4 = mean(d > 1e-4);
fprintf('  n=%d k=%d: max|diff|=%.2e, frac(|diff|>1e-4)=%.2e, NaN mismatch=%.2e\n', ...
    n, par.k, max([d; 0]), frac1e4, fracNaN);
verifyLessThanOrEqual(tc, fracNaN, 1e-3);
verifyLessThanOrEqual(tc, frac1e4, 1e-3);
verifyLessThanOrEqual(tc, median(d), 1e-6);
% Each disaggregated day must reproduce the coarse value on average
[i0, i1] = deal(D.i0, D.i1);
m = squeeze(mean(b, [1 2], 'omitnan'));
smc = double(D.smC(i0:i1));
ok = ~isnan(smc) & ~isnan(m);
verifyLessThan(tc, median(abs(m(ok) - smc(ok))), 1e-3);
end

function test_disaggregate_corrected_runs(tc)
D = make_synthetic(5, 25);
par = struct('alpha', 0.95, 'k', 30, 'L', 0.3);
o = smd.disagg_options('deltaVIIndex', 'corrected');
b = smd.disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, par, D.i0, D.i1, o);
verifySize(tc, b, [5 5 D.i1 - D.i0 + 1]);
end

function test_disaggregate_nan_params(tc)
D = make_synthetic(5, 26);
par = struct('alpha', NaN, 'k', NaN, 'L', NaN);
b = smd.disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, par, D.i0, D.i1);
verifySize(tc, b, [5 5 D.i1 - D.i0 + 1]);
end
