function t = t_quantile(p, df)
%T_QUANTILE Quantile of Student's t distribution (base MATLAB, no toolbox).
%   t = smd.t_quantile(p, df) equals tinv(p, df) from the Statistics and
%   Machine Learning Toolbox for 0 < p < 1 and df > 0, using the relation
%   between the t and beta distributions (betaincinv is in base MATLAB).
%   Returns NaN for df <= 0 or NaN inputs, as tinv does.

t = nan(size(p + df));
p = p + zeros(size(t));
df = df + zeros(size(t));
ok = df > 0 & p > 0 & p < 1;
q = min(p(ok), 1 - p(ok));                         % lower tail probability
x = betaincinv(2*q, df(ok)/2, 0.5);                % I_x(df/2, 1/2) = 2q
v = sqrt(df(ok) .* (1 - x) ./ x);
v(p(ok) < 0.5) = -v(p(ok) < 0.5);
v(p(ok) == 0.5) = 0;
t(ok) = v;
t(p == 0 & df > 0) = -Inf;
t(p == 1 & df > 0) = Inf;
end
