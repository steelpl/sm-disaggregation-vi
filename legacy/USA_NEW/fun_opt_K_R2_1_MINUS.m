function [decayRate,winSize,L,optFit,I,avgd_SM] = fun_opt_K_R2_1_MINUS(VI, SM)%,Initial_all)

VI = double(VI); SM = double(SM);

% options = optimoptions('ga','Display','off');

options = optimoptions('ga','Display','final',...
    'PlotFcn',{@gaplotbestf,@gaplotmaxconstr});

options.UseParallel = 1;
% options.EliteCount = 4;
options.MaxGenerations = 600;

options.InitialPopulationMatrix = [950 200 0.05 0.18]; 
% options.InitialPopulationMatrix = Initial_all; 
% options.MaxGenerations = 100;
options.FunctionTolerance = 1e-5;

% A = [1,0,0,0;... % alpha
%     -1,0,0,0;...
%     0,1,0,0;... % k
%     0,-1,0,0;...
%     0,0,1,0;...% Slope
%     0,0,-1,0;...
%     0,0,0,1;...% Intercept
%     0,0,0,-1]; 
% 
% b = [1;0;... % alpha max/min
%     365;-2;... % k max/min
%     1;0;... % Slope max/min
%     1;1]; % Intercept max/min

LB = [500     2    0  -0.1];
UB = [1000   365 0.9   0.4];

try    
    optimals = ...
        ga(@(x)(fun_cost(x,VI,SM)),4, [],[],[],[],LB,UB,...
        [],[1 2],options);
    
%     optimals = ...
%         ga(@(x)(fun_cost(x,VI,SM)),4, [],[],[],[],LB,UB,...
%         @(x)(nonlcon(x)),[1 2],options);
    
%     optimals = ...
%         ga(@(x)(fun_cost(x,VI,SM)),4, A,b,[],[],[],[],[],2,options);   
    
    decayRate = optimals(1)/1000; 
    winSize = optimals(2);     
    L = optimals(3);     
    I = optimals(4);     
    
    avgd_SM = weightedavg(SM,decayRate,winSize);
%     avgd_SM(1:stIdx-1,:) = [];
%     SM(1:stIdx-1,:) = [];
%     avgd_SM(isnan(SM)) = NaN;
%     
%     VI(1:stIdx-1,:) = [];
    
    avgd_SM_hat = L*VI + I;
    
    SST = (avgd_SM - nanmean(avgd_SM));
    SST = nansum(SST.*SST);
    
    SSR = (avgd_SM - avgd_SM_hat);
    SSR = nansum(SSR.*SSR);
    
    optFit = 1 - SSR/SST; % R squared
    
catch    
    decayRate = NaN;
    winSize = NaN;
    L = NaN;
    I = NaN;
    optFit = NaN;
    avgd_SM = NaN(size(SM,1),1);
    
end

end

% function [c, ceq] = nonlcon(para)
% 
% decay = para(1)/1000;
% wsize = para(2);   
% L = para(3);
% I = para(4);
% 
% c = 1e-10 - decay^wsize;
% ceq = [];
%    
% end

function Cost = fun_cost(para,vi,sm)

decay = para(1)/1000;
wsize = para(2);
L = para(3);
I = para(4);

avgd_sm = weightedavg(sm,decay,wsize);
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


function avgsm = weightedavg(sm,decay_rate,window_size)

avgsm = NaN(size(sm,1) - window_size,1);
for i = window_size+1:size(sm,1)
    
    if i < window_size
        data_segment = sm(1:i,1);    
        
    elseif i >= window_size
        data_segment = sm(i-window_size+1:i,1);
        
    end
    
    weight = [];
    for j = 1:size(data_segment,1)                      
%          weight = [weight; exp(-decay_rate*(size(data_segment,1) - j))];
             
         weight = [weight;decay_rate^(size(data_segment,1) - j)];
        
    end
    
    data_all = [weight.*data_segment,weight];
    
    [any_nan_rows, ~] = find(isnan(data_all));
    data_all(any_nan_rows,:) = [];
        
    avgsm(i,1) = sum(data_all(:,1))/sum(data_all(:,2));

end

end