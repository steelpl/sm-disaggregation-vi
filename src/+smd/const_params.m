function par = const_params(resultsFile)
%CONST_PARAMS Domain-constant parameters = medians of the cell-wise optima.
%   Legacy a6_prepare_FineSMConst.m: medians of columns 19 (alpha), 20 (k),
%   22 (L) and 36 (I) of Dataset_all in Results_<RES>.mat. k is rounded because
%   the median of an even number of integers can be non-integer, which the legacy
%   code would have used as a fractional array index.
D = smd.load_var(resultsFile, 'Dataset_all');
col = @(j) median(cell2mat(D(:, j)), 'omitnan');
par.alpha = col(19);
par.k = round(col(20));
par.L = col(22);
if size(D, 2) >= 36, par.I = col(36); else, par.I = NaN; end
end
