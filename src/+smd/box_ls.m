function [L, I, ssr] = box_ls(x, y, lb, ub)
%BOX_LS Least-squares line y ~ L*x + I with L and I constrained to a box.
%   [L, I] = smd.box_ls(x, y, [Lmin Imin], [Lmax Imax]) uses the pairs where x
%   and y are both finite. The objective is a convex quadratic in (L, I), so the
%   constrained optimum is the unconstrained one if it lies in the box, and
%   otherwise lies on an edge; each edge is a one-dimensional problem solved
%   exactly by clipping. Returns NaN with fewer than two valid pairs.

ok = isfinite(x) & isfinite(y);
x = x(ok); y = y(ok);
L = NaN; I = NaN; ssr = NaN;
if numel(x) < 2, return; end

f = @(a, b) sum((y - a*x - b).^2);
mx = mean(x); my = mean(y);
sxx = sum((x - mx).^2);
if sxx > 0
    a = sum((x - mx) .* (y - my)) / sxx;
else
    a = 0;
end
b = my - a*mx;
if a >= lb(1) && a <= ub(1) && b >= lb(2) && b <= ub(2)
    L = a; I = b; ssr = f(a, b);
    return
end

clip = @(v, lo, hi) min(max(v, lo), hi);
cand = zeros(0, 2);
for a = [lb(1) ub(1)]                              % edges with L fixed
    cand(end+1, :) = [a, clip(my - a*mx, lb(2), ub(2))]; %#ok<AGROW>
end
sx2 = sum(x.^2);
for b = [lb(2) ub(2)]                              % edges with I fixed
    if sx2 > 0, a = sum(x .* (y - b)) / sx2; else, a = 0; end
    cand(end+1, :) = [clip(a, lb(1), ub(1)), b]; %#ok<AGROW>
end
s = arrayfun(@(i) f(cand(i,1), cand(i,2)), 1:size(cand, 1));
[ssr, j] = min(s);
L = cand(j, 1); I = cand(j, 2);
end
