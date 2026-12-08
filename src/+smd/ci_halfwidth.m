function hw = ci_halfwidth(x, alpha)
%CI_HALFWIDTH Half-width of the two-sided t confidence interval of the mean.
%   Reproduces (ci(2)-ci(1))/2 from [~,~,ci] = ttest(x) (NaN omitted) without
%   the overhead of ttest. Returns NaN for fewer than two valid values.
%   Uses smd.t_quantile, so no toolbox is needed.

if nargin < 2, alpha = 0.05; end
x = x(~isnan(x));
n = numel(x);
xmean = mean(x);
ser = std(x) ./ sqrt(n);
crit = smd.t_quantile(1 - alpha/2, n - 1) .* ser;
ci = [xmean - crit, xmean + crit];
hw = (ci(2) - ci(1)) / 2;
end
