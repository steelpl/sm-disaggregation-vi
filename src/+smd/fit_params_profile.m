function par = fit_params_profile(vi, sm, preset)
%FIT_PARAMS_PROFILE Base-MATLAB alternative to the GA parameter search.
%   par = smd.fit_params_profile(vi, sm, preset) maximises the same R^2 as
%   smd.fit_params_ga without the Global Optimization Toolbox:
%     * every integer window k within the preset bounds is tried;
%     * for each k, alpha is found with fminbnd (plus both bounds);
%     * for each (alpha, k), L and I are the box-constrained least-squares line
%       (smd.box_ls), which maximises R^2 for fixed alpha and k because SST does
%       not depend on L and I.
%   For the 'minus' preset alpha is rounded to the 1/1000 grid used there.
%   Deterministic; usually reaches an R^2 at least as high as the GA, but the
%   parameters can differ where the R^2 surface is flat.

if nargin < 3 || isempty(preset), preset = 'simple'; end
P = smd.ga_preset(preset);
vi = double(vi(:)); sm = double(sm(:));
s = P.alphaScale;
aLo = P.lb(1)/s; aHi = P.ub(1)/s;
lbLI = P.lb(3:4); ubLI = P.ub(3:4);

par = struct('alpha', NaN, 'k', NaN, 'L', NaN, 'I', NaN, 'R2', NaN, 'message', '');
best = -Inf;
fopt = optimset('TolX', 1e-4, 'MaxFunEvals', 60, 'Display', 'off');
for k = ceil(P.lb(2)) : floor(P.ub(2))
    negR2 = @(a) -profile_r2(a, k);
    aStar = fminbnd(negR2, aLo, aHi, fopt);
    if s > 1
        aStar = round(aStar*s)/s;
    end
    for a = unique([aStar, aLo, aHi])
        r = profile_r2(a, k);
        if r > best
            best = r;
            [L, I] = smd.box_ls(vi, smd.weighted_avg(sm, a, k), lbLI, ubLI);
            par.alpha = a; par.k = k; par.L = L; par.I = I; par.R2 = r;
        end
    end
end
if ~isfinite(best)
    par.message = 'No finite R^2 for any window length.';
end

    function r = profile_r2(aa, kk)
        y = smd.weighted_avg(sm, aa, kk);
        [Lp, Ip] = smd.box_ls(vi, y, lbLI, ubLI);
        if isnan(Lp)
            r = -Inf;
        else
            r = smd.r2_legacy(y, Lp*vi + Ip);
            if ~isfinite(r), r = -Inf; end
        end
    end
end
