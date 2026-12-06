function r2 = r2_legacy(y, yhat)
%R2_LEGACY Coefficient of determination exactly as computed in the legacy code.
%   r2 = 1 - SSR/SST with SST = sum((y - mean(y)).^2) and SSR = sum((y - yhat).^2),
%   each sum omitting NaN independently. Note: SST and SSR can therefore use
%   different samples when yhat has NaN where y does not (see docs/KNOWN_ISSUES.md).

ybar = mean(y, 'omitnan');
SST = sum((y - ybar).^2, 'omitnan');
SSR = sum((y - yhat).^2, 'omitnan');
r2 = 1 - SSR / SST;
end
