% VERBATIM fun_cost from legacy/USA_NEW/fun_opt_K_R2_1_SIMPLE.m (local function made public).
function Cost = legacy_cost_r2(para,vi,sm)

decay = para(1);
wsize = para(2);
L = para(3);
I = para(4);

avgd_sm = legacy_weightedavg(sm,decay,wsize);
% avgd_sm(1:stIdx-1,:) = [];
% sm(1:stIdx-1,:) = [];
% avgd_sm(isnan(sm)) = NaN;
% 
% vi(1:stIdx-1,:) = [];

avgd_sm_hat = L*vi + I;

SST = (avgd_sm - nanmean(avgd_sm));
SST = nansum(SST.*SST);

SSR = (avgd_sm - avgd_sm_hat);
SSR = nansum(SSR.*SSR);

Rsquared = 1 - SSR/SST;

Cost = -Rsquared;

end


