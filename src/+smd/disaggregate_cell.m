function smFine = disaggregate_cell(smC, viC, viF, thetaS, par, i0, i1, opts)
%DISAGGREGATE_CELL Disaggregate the coarse SM series of one coarse cell.
%   smFine = smd.disaggregate_cell(smC, viC, viF, thetaS, par, i0, i1)
%   smFine = smd.disaggregate_cell(..., opts)      % opts from smd.disagg_options
%
%   smC     [T x 1]      coarse SM (daily)
%   viC     [T x 1]      coarse VI (daily)
%   viF     [n x n x T]  fine VI within the coarse cell (daily)
%   thetaS  [n x n]      saturated SM of the fine pixels
%   par     struct with alpha (decay), k (window, days) and L (VI slope)
%   i0, i1  first/last day index of the processing period (i0-k >= 1)
%
%   smFine  [n x n x (i1-i0+1)] single
%
%   Algorithm (legacy fun_prepare_FineSM.m): during a k-day warm-up and on days
%   where the model is not applicable, coarse SM is distributed in proportion to
%   the rescaled fine VI. Otherwise each fine pixel is solved from
%     WA_k(SM)_t = L*dVI_t + WA_k(SM)_{t-1},
%   with WA_k the exponentially weighted k-day mean, followed by the iterative
%   bias correction in smd.bias_correct.
%
%   Optimisation vs legacy: the per-pixel double loop with element-by-element
%   weight vectors is replaced by array operations over the [n x n x k] window;
%   weights are computed once per cell. Numerical classes follow the legacy
%   code (single for fine arrays) so that outputs agree to single precision.

if nargin < 8 || isempty(opts)
    opts = smd.disagg_options();
end

[n1, n2, ~] = size(viF);
p = n1 * n2;
nSteps = i1 - i0 + 1;

alpha = par.alpha;
k = par.k;
L = par.L;
badPar = any(isnan([alpha, k, L]));
if badPar
    % Legacy code errors on NaN parameters (NaN-sized array); here the whole
    % period falls back to VI-proportional distribution instead.
    k = 0;
else
    k = round(k);
end
if i0 - k < 1
    error('smd:disaggregate_cell:warmup', ...
        'Warm-up period (k = %d days) starts before the first day of the series.', k);
end

switch opts.maxSMMode
    case 'legacy',  maxSM = thetaS(end, end);
    case 'cellmax', maxSM = max(thetaS(:));
    otherwise, error('smd:disaggregate_cell:maxSMMode', 'Unknown maxSMMode.');
end
useCounterIdx = strcmp(opts.deltaVIIndex, 'legacy');

if k > 0
    w = reshape(single(alpha .^ (k - (1:k))), 1, 1, k);   % oldest ... newest (=1)
end

smFine = nan(n1, n2, nSteps + k, 'single');
t = 0;
for cd = i0 - k : i1
    t = t + 1;
    smc = smC(cd);
    if isnan(smc)
        continue
    end

    % Fine VI rescaled so that its mean equals the coarse VI, then the
    % VI-proportional SM field whose mean equals the coarse SM.
    vf = viF(:, :, cd);
    vf = (sum(~isnan(vf(:))) * viC(cd) / sum(vf(:), 'omitnan')) .* vf;
    smProp = (sum(~isnan(vf(:))) * smc / sum(vf(:), 'omitnan')) .* vf;

    if t <= k || badPar
        smFine(:, :, t) = smProp;                     % warm-up / no parameters
        continue
    end

    hw = smd.ci_halfwidth(smC(cd-k+1:cd));
    if hw > opts.ciHalfWidthMax || isnan(smC(cd-k))
        smFine(:, :, t) = smProp;                     % coarse SM too variable / gap
        continue
    end

    % Weighted mean over t-k .. t-1
    prev = smFine(:, :, t-k:t-1);
    okP = ~isnan(prev);
    wp = w .* prev;  wp(~okP) = 0;
    avgPrev = sum(wp, 3) ./ sum(w .* okP, 3);

    % Weighted sums over t-k+1 .. t (day t itself not yet known: weight 1 added)
    cur = smFine(:, :, t-k+1:t);
    okC = ~isnan(cur);
    wc = w .* cur;  wc(~okC) = 0;
    sumWSM = sum(wc, 3);
    sumW = sum(w .* okC, 3) + 1;

    if useCounterIdx, tv = t; else, tv = cd; end
    dVI = viF(:, :, tv) - viF(:, :, tv-1);

    ok = avgPrev >= 0 & okP(:, :, 1) & sumW > 1 & sumWSM > 0;
    est = nan(n1, n2, 'single');
    est(ok) = sumW(ok) .* (L * dVI(ok) + avgPrev(ok)) - sumWSM(ok);

    smFine(:, :, t) = smd.bias_correct(est, smProp, smc, maxSM, p, opts);
end

smFine(:, :, 1:k) = [];
end
