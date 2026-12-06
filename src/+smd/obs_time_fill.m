function tObs = obs_time_fill(tObs, tStart)
%OBS_TIME_FILL Fill gaps in a daily series of observation times (datenum).
%   Port of the legacy logic in fun_prepare_VI.m: a missing first value is set
%   to tStart, interior gaps are linearly interpolated and a missing last value
%   is set to the previous value + 1 (trailing runs longer than one day stay NaN,
%   as in the legacy code).

tObs = tObs(:);
if isnan(tObs(1))
    tObs(1) = tStart;
end
gap = isnan(tObs);
idx = (1:numel(tObs)).';
tObs(gap) = interp1(idx(~gap), tObs(~gap), idx(gap));
if isnan(tObs(end))
    tObs(end) = tObs(end-1) + 1;
end
end
