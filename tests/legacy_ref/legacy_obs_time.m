function dateNumsSM = legacy_obs_time(dateNumsSM, startDate)
% VERBATIM observation-time gap filling from legacy/USA_NEW/fun_prepare_VI.m.
if isnan(dateNumsSM(1,1)) == 1
    dateNumsSM(1,1) = datenum(num2str(startDate),'yyyymmdd');
    
end

nanx = isnan(dateNumsSM);
t = 1:numel(dateNumsSM);
dateNumsSM(nanx) = interp1(t(~nanx), dateNumsSM(~nanx), t(nanx));

if isnan(dateNumsSM(end,1)) == 1
    dateNumsSM(end,1) = dateNumsSM(end-1,1) + 1;
end
end
