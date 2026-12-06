function par = fit_params_ga(vi, sm, preset, opts)
%FIT_PARAMS_GA Estimate (alpha, k, L, I) for one coarse cell by genetic algorithm.
%   par = smd.fit_params_ga(vi, sm) maximises the R^2 between the exponentially
%   weighted SM average smd.weighted_avg(sm, alpha, k) and the linear VI model
%   L*vi + I, as in the legacy fun_opt_K_R2_1* functions.
%
%   par = smd.fit_params_ga(vi, sm, preset, Name=Value)
%     preset       see smd.ga_preset ('simple' default)
%     UseParallel  GA population evaluation in parallel (default false). With
%                  the vectorised cost, parallelising over cells (parfor in the
%                  drivers) is far more efficient than inside GA.
%     Display      GA display level (default 'off')
%     Seed         RNG seed for reproducible runs (default [] = do not reset)
%
%   Output struct: alpha, k, L, I, R2, message ('' on success).

arguments
    vi double {mustBeVector}
    sm double {mustBeVector}
    preset (1,:) char = 'simple'
    opts.UseParallel (1,1) logical = false
    opts.Display (1,:) char = 'off'
    opts.Seed double = []
end

vi = vi(:);
sm = sm(:);
P = smd.ga_preset(preset);

o = optimoptions('ga', 'Display', opts.Display, 'UseParallel', opts.UseParallel, ...
    'InitialPopulationMatrix', P.x0);
if ~isempty(P.MaxGenerations),    o.MaxGenerations = P.MaxGenerations; end
if ~isempty(P.FunctionTolerance), o.FunctionTolerance = P.FunctionTolerance; end
if ~isempty(opts.Seed),           rng(opts.Seed, 'twister'); end

s = P.alphaScale;
cost = @(x) -smd.r2_legacy(smd.weighted_avg(sm, x(1)/s, x(2)), x(3)*vi + x(4));

par = struct('alpha', NaN, 'k', NaN, 'L', NaN, 'I', NaN, 'R2', NaN, 'message', '');
try
    x = ga(cost, 4, [], [], [], [], P.lb, P.ub, [], P.intcon, o);
    par.alpha = x(1) / s;
    par.k = x(2);
    par.L = x(3);
    par.I = x(4);
    par.R2 = -cost(x);
catch ME
    % The legacy code silently returned NaN parameters on failure; keep that
    % behaviour but record the reason.
    par.message = ME.message;
end
end
