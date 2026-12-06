function [decayRate,winSize,L,optFit,I,avgd_SM] = fun_opt_K_R2_1(VI, SM)

VI = double(VI); SM = double(SM);

options = optimoptions('ga','Display','final',...
    'PlotFcn',{@gaplotbestf,@gaplotmaxconstr});

options.UseParallel = 1;

options.InitialPopulationMatrix = [0.98 100 0.2 0.2]; 
% options.MaxGenerations = 100;
% options.FunctionTolerance = 1e-4;

A = [1,0,0,0;... % alpha
    -1,0,0,0;...
    0,1,0,0;... % k
    0,-1,0,0;...
    0,0,1,0;...% Slope
    0,0,-1,0;...
    0,0,0,1;...% constrain for order and m
    0,0,0,-1]; 
     

b = [1;0;... % alpha max/min
    365;-2;... % k max/min
    1;0;... % Slope max/min
    1;1]; % Intercept max/min
try
    optimals = ...
        ga(@(x)(fun_cost(x,VI,SM)),4, A,b,[],[],[],[],[],2,options);   
    
    decayRate = optimals(1); 
    winSize = optimals(2);     
    L = optimals(3);     
    I = optimals(4);         
    
    avgd_SM = weightedavg(SM,decayRate,winSize);
%     avgd_SM(1:stIdx-1,:) = [];
%     SM(1:stIdx-1,:) = [];
%     avgd_SM(isnan(SM)) = NaN;
    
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

function Cost = fun_cost(para,vi,sm)

decay = para(1);
wsize = para(2);
L = para(3);
I = para(4);

avgd_sm = weightedavg(sm,decay,wsize);
% avgd_sm(1:stIdx-1,:) = [];
% sm(1:stIdx-1,:) = [];
% avgd_sm(isnan(sm)) = NaN;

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



% function [decayRate,winSize,L,optFit,I,O,M,avgd_SM] = fun_opt_K_R2_1(VI, SM)
% 
% VI = double(VI); SM = double(SM);
% 
% options = optimoptions('ga','Display','final',...
%     'PlotFcn',{@gaplotbestf,@gaplotmaxconstr});
% 
% options.UseParallel = 1;
% 
% options.InitialPopulationMatrix = [0.98 100 0.3 0.1 2 2]; 
% % options.MaxGenerations = 100;
% % options.FunctionTolerance = 1e-4;
% 
% A = [1,0,0,0,0,0;... % alpha
%     -1,0,0,0,0,0;...
%     0,1,0,0,0,0;... % k
%     0,-1,0,0,0,0;...
%     0,0,1,0,0,0;...% Slope
%     0,0,-1,0,0,0;...
%     0,0,0,1,0,0;...% Intercept
%     0,0,0,-1,0,0;...
%     0,0,0,0,1,0;...% order
%     0,0,0,0,-1,0;...
%     0,0,0,0,0,1;...% m
%     0,0,0,0,0,-1;...
%     0,0,0,0,1,-2]; % constrain for order and m
%      
% 
% b = [1;0;... % alpha max/min
%     365;-2;... % k max/min
%     1;0;... % Slope max/min
%     1;0;... % Intercept max/min
%     100;0;... % order max/min
%     100;0;... % m max/min
%     0]; 
% try
%     optimals = ...
%         ga(@(x)(fun_cost(x,VI,SM)),6, A,b,[],[],[],[],[],[2 5 6],options);   
%     
%     decayRate = optimals(1); 
%     winSize = optimals(2);     
%     L = optimals(3);     
%     I = optimals(4);     
%     O = optimals(5);     
%     M = optimals(6);     
%     
%     VI = sgolayfilt(VI,O,2*M+1);
%     
%     avgd_SM = weightedavg(SM,decayRate,winSize);
%     avgd_SM_hat = L*VI + I;
%     
%     SST = (avgd_SM - nanmean(avgd_SM));
%     SST = nansum(SST.*SST);
%     
%     SSR = (avgd_SM - avgd_SM_hat);
%     SSR = nansum(SSR.*SSR);
%     
%     optFit = 1 - SSR/SST; % R squared
%     
% catch    
%     decayRate = NaN;
%     winSize = NaN;
%     L = NaN;
%     I = NaN;
%     O = NaN;
%     M = NaN;
%     optFit = NaN;
%     avgd_SM = NaN(size(SM,1),1);
%     
% end
% 
% end
% 
% function Cost = fun_cost(para,vi,sm)
% 
% decay = para(1);
% wsize = para(2);
% L = para(3);
% I = para(4);
% O = para(5);
% M = para(6);
% 
% vi = sgolayfilt(vi,O,2*M+1);
% 
% avgd_sm = weightedavg(sm,decay,wsize);
% avgd_sm_hat = L*vi + I;
% 
% SST = (avgd_sm - nanmean(avgd_sm));
% SST = nansum(SST.*SST);
% 
% SSR = (avgd_sm - avgd_sm_hat);
% SSR = nansum(SSR.*SSR);
% 
% Rsquared = 1 - SSR/SST;
% 
% Cost = -Rsquared;
% 
% end
% 
% 
% function avgsm = weightedavg(sm,decay_rate,window_size)
% 
% avgsm = NaN(size(sm,1) - window_size,1);
% for i = window_size+1:size(sm,1)
%     
%     if i < window_size
%         data_segment = sm(1:i,1);    
%         
%     elseif i >= window_size
%         data_segment = sm(i-window_size+1:i,1);
%         
%     end
%     
%     weight = [];
%     for j = 1:size(data_segment,1)                      
% %          weight = [weight; exp(-decay_rate*(size(data_segment,1) - j))];
%              
%          weight = [weight;decay_rate^(size(data_segment,1) - j)];
%         
%     end
%     
%     data_all = [weight.*data_segment,weight];
%     
%     [any_nan_rows, ~] = find(isnan(data_all));
%     data_all(any_nan_rows,:) = [];
%         
%     avgsm(i,1) = sum(data_all(:,1))/sum(data_all(:,2));
% 
% end
% 
% end