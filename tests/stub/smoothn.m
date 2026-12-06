function z = smoothn(y, varargin)
%SMOOTHN Test stub (NOT the real smoothn): fills NaN with a 5-point moving mean
%   along the third dimension and returns double. Used only by test_vi_to_daily
%   when File Exchange #25634 is not installed.
z = double(y);
z = fillmissing(z, 'movmean', 5, 3);
z = fillmissing(z, 'nearest', 3);
end
