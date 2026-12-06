function [decay,w_size,L,optFit,avgd_SM] = fun_opt_K(initialk,VI, SM, intercept)

initialk = double(initialk);
VI = double(VI);
SM = double(SM);

options = optimoptions('ga','Display','final',...
    'PlotFcn',{@gaplotbestf,@gaplotmaxconstr});

% options = optimoptions('fmincon','Algorithm','interior-point','Display','off',...
%     'StepTolerance',1e-10);

x0 = [0.5 initialk]; % initial value of decay rate, window_size Start point (row vector)
options.InitialPopulationMatrix = x0;
options.MaxGenerations = 100;
options.FunctionTolerance = 1e-4;

A = [1,0;...
    -1,0;...
    0,1;...
    0,-1];

b = [1;...
    0;...
    80;...
    -80];

try
    optimals = ...
        ga(@(x)(fun_cost(x,VI,SM)),2, A,b,[],[],[],[],[],2,options);
    
%     optimals = ...
%         fmincon(@(x)(fun_cost(x,VI,SM,intercept)),...
%         x0, A,b,[],[],[],[],[],options);
    
    decay = optimals(1);
    w_size = optimals(2); %w_size = round(w_size);
    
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
decay = x(1);
wsize = x(2); %wsize = round(wsize);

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
        
         weight = [weight;decay_rate^(size(data_segment,1) - j)];
        
    end
    
    data_all = [weight.*data_segment,weight];
    
    [any_nan_rows, ~] = find(isnan(data_all));
    data_all(any_nan_rows,:) = [];
        
    avgsm(i,1) = sum(data_all(:,1))/sum(data_all(:,2));

end

end

% function [decay,w_size,L,Rsquared,avgd_SM] = fun_opt_K(k,VI, SM, intercept)
% 
% k = double(k);
% VI = double(VI);
% SM = double(SM);
% 
% options = optimoptions('fmincon','Algorithm','interior-point','Display','off',...
%     'StepTolerance',1e-10);
% 
% x0 = [0.5;k]; % initial value of decay rate; window_size
% 
% A = [1,0;-1,0;0,1;0,-1];
% b = [1;0;100;-2];
% 
% try
%     optimals = ...
%         fmincon(@(x)(fun_cost(x,VI,SM,intercept)),...
%         x0, A,b,[],[],[],[],[],options);
%     
%     decay = optimals(1,1);
%     w_size = optimals(2,1); w_size = round(w_size);
%     
%     avgd_SM = weightedavg(SM,decay,w_size);
%     
%     if intercept == 1 % with intercept
%         mdl = fitlm(VI,avgd_SM);
%         L = table2array(mdl.Coefficients(2,1)); % Slope
%         
%     elseif intercept == 0 % without intercept
%         mdl = fitlm(VI,avgd_SM,'Intercept',false);
%         L = table2array(mdl.Coefficients(1,1)); % Slope
%         
%     end
%     
%     Rsquared  = mdl.Rsquared.Ordinary;
%     
% catch
%     
%     decay = NaN;
%     w_size = NaN;
%     L = NaN;
%     Rsquared = NaN;
%     avgd_SM = NaN*ones(size(SM,1),1);
%     
% end
% 
% end
% 
% function Cost = fun_cost(x,vi,sm,intercept)
% 
% % Weighted average
% decay = x(1,1);
% wsize = x(2,1); wsize = round(wsize);
% 
% avgd_sm = weightedavg(sm, decay, wsize);
% 
% if intercept == 1 % with intercept
%     mdl = fitlm(vi,avgd_sm);
%     
% elseif intercept == 0 % without intercept
%     mdl = fitlm(vi,avgd_sm,'Intercept',false);    
%     
% end
% 
% Rsquared  = mdl.Rsquared.Ordinary;
% Cost = 1 - Rsquared;
% 
% end
% 
% function avgsm = weightedavg(sm,decay_rate,window_size)
% 
% avgsm = NaN*ones(size(sm,1),1);
% for i = 1:size(sm,1)
%     
%     if i < window_size
%         data = sm(1:i,1);    
%     elseif i >= window_size
%         data = sm(i-window_size+1:i,1);
%     end
%     
%     weight = [];
%     for j = 1:size(data,1)               
%         
%          weight = [weight;decay_rate^(size(data,1) - j)];
%         
%     end
%     
%     data_all = [weight.*data,weight];
%     
%     [any_nan_rows, ~] = find(isnan(data_all));
%     data_all(any_nan_rows,:) = [];
%         
%     avgsm(i,1) = sum(data_all(:,1))/sum(data_all(:,2));
% 
% end
% 
% end
% 
% 
