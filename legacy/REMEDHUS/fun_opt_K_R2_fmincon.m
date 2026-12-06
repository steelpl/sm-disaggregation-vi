function [decayRate,winSize,L,optFit,avgd_SM] = fun_opt_K_R2(initial_k,VI, SM, intercept)

initial_k = double(initial_k); VI = double(VI); SM = double(SM);

options = optimoptions('fmincon','Algorithm','interior-point','Display','off',...
    'StepTolerance',1e-10);

% options = optimoptions('ga','Display','final',...
%     'PlotFcn',{@gaplotbestf,@gaplotmaxconstr});

% initial value of decay rate, window_size Start point (row vector)
% options.InitialPopulationMatrix = 0.5; 
% options.InitialPopulationMatrix = [1 initial_k]; 
% options.MaxGenerations = 100;
% options.FunctionTolerance = 1e-4;
% options.ConstraintTolerance = 1e-6;

A = [1;-1]; 
b = [1;0];

% A = [1,0;...
%     -1,0;...
%     0,1;...
%     0,-1]; 
% b = [1;...
%     0;...
%     365;...
%     -2];
try
    optimals = ...
        fmincon(@(x)(fun_cost(x,VI,SM,intercept)),...
        0.5, A,b,[],[],[],[],[],options);
%     optimals = ...
%         ga(@(x)(fun_cost(x,VI,SM,intercept)),1, A,b);%,[],[],[],[],[],[],options);   
    
    decayRate = optimals; winSize = 50;     
%     decayRate = optimals(1); winSize = optimals(2);     
    avgd_SM = weightedavg(SM,decayRate,winSize);
    
    if intercept == 1 % with intercept
        mdl = fitlm(VI,avgd_SM);
        L = table2array(mdl.Coefficients(2,1)); % Slope
        
    elseif intercept == 0 % without intercept
        mdl = fitlm(VI,avgd_SM,'Intercept',false);
        L = table2array(mdl.Coefficients(1,1)); % Slope
        
    end    
    optFit  = mdl.Rsquared.Ordinary;
    
catch    
    decayRate = NaN;
    winSize = NaN;
    L = NaN;
    optFit = NaN;
    avgd_SM = NaN(size(SM,1),1);
    
end

end

function Cost = fun_cost(para,vi,sm,intC)

decay = para; wsize = 50; 
% decay = para(1); wsize = para(2); 
avgd_sm = weightedavg(sm, decay, wsize);

if intC == 1 % with intercept
    mdl = fitlm(vi,avgd_sm);    
    
elseif intC == 0 % without intercept
    mdl = fitlm(vi,avgd_sm,'Intercept',false);    
    
end

Rsquared  = mdl.Rsquared.Ordinary;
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