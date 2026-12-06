function [decay,w_size,L,optFit,avgd_SM] = fun_opt_K(initial_k,VI, SM, intercept)

initial_k = double(initial_k); VI = double(VI); SM = double(SM);

options = optimoptions('ga','Display','final',...
    'PlotFcn',{@gaplotbestf,@gaplotmaxconstr});

options.InitialPopulationMatrix = [0.5 initial_k]; % initial value of decay rate, window_size Start point (row vector)
options.MaxGenerations = 100;
options.FunctionTolerance = 1e-4;

A = [1,0;-1,0;0,1;0,-1];
b = [1;0;365;-2];

try
    optimals = ...
        ga(@(x)(fun_cost(x,VI,SM)),2, A,b,[],[],[],[],[],2,options);   
    
    decay = optimals(1); w_size = optimals(2);     
    avgd_SM = weightedavg(SM,decay,w_size);
    
    [R,~] = corrcoef(VI, avgd_SM,'rows','pairwise');
    R = R(2,1);
    
    optFit  = R;
    
    if intercept == 1 % with intercept
        mdl = fitlm(VI,avgd_SM);
        L = table2array(mdl.Coefficients(2,1)); % Slope
        
    elseif intercept == 0 % without intercept
        mdl = fitlm(VI,avgd_SM,'Intercept',false);
        L = table2array(mdl.Coefficients(1,1)); % Slope
        
    end
    
%     optFit  = mdl.Rsquared.Ordinary;
    
catch
    
    decay = NaN;
    w_size = NaN;
    L = NaN;
    optFit = NaN;
    avgd_SM = NaN(size(SM,1),1);
    
end

end

function Cost = fun_cost(x,vi,sm)

% Weighted average
decay = x(1); wsize = x(2); 
avgd_sm = weightedavg(sm, decay, wsize);

[R,~] = corrcoef(vi, avgd_sm,'rows','pairwise');
R = R(2,1);

Cost = - R;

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
         weight = [weight; exp(-decay_rate*(size(data_segment,1) - j))];
             
%          weight = [weight;decay_rate^(size(data_segment,1) - j)];
        
    end
    
    data_all = [weight.*data_segment,weight];
    
    [any_nan_rows, ~] = find(isnan(data_all));
    data_all(any_nan_rows,:) = [];
        
    avgsm(i,1) = sum(data_all(:,1))/sum(data_all(:,2));

end

end