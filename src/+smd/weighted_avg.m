function avg = weighted_avg(sm, alpha, k)
%WEIGHTED_AVG Exponentially weighted trailing mean of a daily series.
%   avg = smd.weighted_avg(sm, alpha, k) returns, for each day i > k,
%
%       avg(i) = sum_{m=0..k-1} alpha^m * sm(i-m) / sum_{m=0..k-1} alpha^m
%
%   where both sums run over non-NaN values of sm only. avg(1:k) = NaN and a
%   window with no valid value gives NaN, as in the legacy code.
%
%   sm may be a column vector or a matrix (one series per column).
%
%   Replaces legacy weightedavg / fun_waSM. The legacy version rebuilt the
%   weight vector element by element for every day (O(N*k) with array growth);
%   this version uses two FIR filters and is typically 2-3 orders of magnitude
%   faster, which matters because it is the inner loop of the GA cost.

k = round(k);
sm = double(sm);
n = size(sm, 1);

w = alpha .^ (0:k-1).';          % w(1) = alpha^0 applies to the current day
valid = ~isnan(sm);
x = sm;
x(~valid) = 0;

num = filter(w, 1, x);
den = filter(w, 1, double(valid));

avg = num ./ den;                % 0/0 -> NaN for windows without data
avg(den == 0) = NaN;
avg(1:min(k, n), :) = NaN;       % legacy convention: first k days undefined
end
