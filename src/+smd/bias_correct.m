function est = bias_correct(est, fill, smc, maxSM, p, opts)
%BIAS_CORRECT Legacy iterative correction so the fine-cell mean matches coarse SM.
%   est    model estimate on the fine grid of one coarse cell (NaN = no estimate)
%   fill   VI-proportional SM used to fill pixels without a valid estimate
%   smc    coarse SM of the day
%   maxSM  scalar upper bound (legacy: saturated SM of the last fine pixel)
%   p      number of fine pixels in the coarse cell
%
%   Logic is a line-by-line port of the legacy 'Bias correction' block in
%   fun_prepare_FineSM.m; only nanmean was replaced by mean(...,'omitnan').

tol = opts.biasTol;
step = opts.biasStep;
maxIter = opts.biasMaxIter;

diffMean = Inf;
count = 0;
while diffMean > tol
    a2 = -9999;
    while a2 < 0 || a2 > maxSM
        est = (est - mean(est(:), 'omitnan')) + smc;
        est(est < 0 | est > maxSM) = NaN;

        a1 = mean(est(:), 'omitnan');
        b1 = sum(~isnan(est(:)));
        a2 = ((smc * p) - a1 * b1) / (p - b1);   % mean required in the unfilled pixels

        if isnan(a2) || isinf(a2)
            break
        elseif a2 >= 0 && a2 <= maxSM
            break
        end

        if a2 < 0
            est = est - step;
        elseif a2 > maxSM
            est = est + step;
        end
    end

    if ~isnan(a2) && ~isinf(a2) && a2 >= 0 && a2 <= maxSM
        fill(~isnan(est)) = NaN;
        fill = (fill - mean(fill(:), 'omitnan')) + a2;
    end

    gap = isnan(est);
    est(gap) = fill(gap);

    diffMean = abs(mean(est(:), 'omitnan') - smc);

    count = count + 1;
    if count > maxIter
        break
    end
end
end
