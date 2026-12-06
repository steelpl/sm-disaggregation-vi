function T = bench_speed()
%BENCH_SPEED Wall-clock comparison of legacy and optimised kernels.
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'), here, fullfile(here, 'legacy_ref'));
rows = {};

% 1) GA cost evaluation (weighted average + R2), k = 100
rng(1);
vi = 0.4 + 0.2*rand(1095, 1); sm = 0.2 + 0.1*rand(1095, 1); sm(rand(1095,1) < 0.3) = NaN;
x = [0.95 100 0.3 0.1];
nRep = 20;
tic; for i = 1:nRep, legacy_cost_r2(x, vi, sm); end; tL = toc/nRep;
tic; for i = 1:200*nRep, -smd.r2_legacy(smd.weighted_avg(sm, x(1), x(2)), x(3)*vi + x(4)); end; tN = toc/(200*nRep);
rows(end+1, :) = {'GA cost evaluation (k=100)', tL, tN};

% 2) Full GA fit (optimised only; legacy estimated from evaluations x cost)
D = make_synthetic(5, 11);
tic; par = smd.fit_params_ga(double(D.viC), double(D.smC), 'simple', 'Seed', 1); tFit = toc;
nEval = estimate_evals(double(D.viC), double(D.smC));
rows(end+1, :) = {sprintf('GA fit, one cell (~%d evaluations; legacy estimated)', nEval), nEval*tL, tFit};

% 3) Disaggregation of one coarse cell
for n = [5 25]
    D = make_synthetic(n, 21);
    p = struct('alpha', 0.95, 'k', 100, 'L', 0.3);
    tic; legacy_disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, p.alpha, p.k, p.L, D.i0, D.i1); tL = toc;
    tic; smd.disaggregate_cell(D.smC, D.viC, D.viF, D.thetaS, p, D.i0, D.i1); tN = toc;
    rows(end+1, :) = {sprintf('Disaggregation, one cell %dx%d, k=100, 730 days', n, n), tL, tN}; %#ok<AGROW>
end

% 4) QA decoding of one 0.01-deg CONUS composite
qa = uint16(randi([0 65535], 2525, 5825));
tic; legacy_vi_qc(qa, 2525, 5825); tL = toc;
tic; smd.modis_vi_qc(qa); tN = toc;
rows(end+1, :) = {'QA decoding, 2525x5825 raster', tL, tN};

T = cell2table(rows, 'VariableNames', {'Kernel', 'Legacy_s', 'Optimised_s'});
T.Speedup = T.Legacy_s ./ T.Optimised_s;
disp(T);
fprintf('GA fit: alpha=%.3f k=%d L=%.3f I=%.3f R2=%.3f\n', par.alpha, par.k, par.L, par.I, par.R2);
end

function n = estimate_evals(vi, sm)
n = 0;
cost = @(x) count_cost(x, vi, sm);
P = smd.ga_preset('simple');
o = optimoptions('ga', 'Display', 'off', 'InitialPopulationMatrix', P.x0, ...
    'FunctionTolerance', P.FunctionTolerance);
rng(1);
ga(cost, 4, [], [], [], [], P.lb, P.ub, [], P.intcon, o);
    function c = count_cost(x, vi, sm)
        n = n + 1;
        c = -smd.r2_legacy(smd.weighted_avg(sm, x(1), x(2)), x(3)*vi + x(4));
    end
end
