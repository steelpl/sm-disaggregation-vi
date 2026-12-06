function sm = fun_opt_sm(LP_coarse, SM_fine, VI_fine)

LP_coarse = double(LP_coarse);
SM_fine = double(SM_fine);
VI_fine = double(VI_fine);

options = optimoptions('fmincon','Algorithm','interior-point','Display','off',...
    'StepTolerance',1e-4);

try    
    sm = ...
        fmincon(@(sm_t)(fun_cost(sm_t,SM_fine, VI_fine,LP_coarse)),...
        0.5, [],[],[],[],0,0.99,[],options);
catch    
    sm = NaN;
end


end

function Cost = fun_cost(sm_t, sm, vi, LP)

mdl = fitlm(vi,[sm;sm_t],'Intercept',false);
LP_fine = table2array(mdl.Coefficients(1,1)); % Slope

Cost = sqrt((LP_fine-LP)^2);

% if Cost > 1
%     Cost = 9999;
% end

end
