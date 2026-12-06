function LP_opt = fun_opt_LP(InitialLP,minLP,maxLP,vtci,coarseSM,sms)

options = optimoptions('fmincon','Algorithm','interior-point','Display','off',...
    'StepTolerance',1e-2);

try    
    [LP_opt, ~] = ...
        fmincon(@(l)(fun_cost(l, vtci,coarseSM,sms)),...
        InitialLP, [],[],[],[],minLP,maxLP,[],options);
catch
    LP_opt = InitialLP;
end


end

function Cost = fun_cost(LP, vtci_ij, SM_coarse,sm_t1)
 
noObs = sum(~isnan(sm_t1)); 

SM_disagg = (LP*vtci_ij)*(noObs+1) - nansum(sm_t1);
[R,~] = corrcoef([sm_t1;SM_disagg],SM_coarse, 'rows','pairwise');
R = R(2,1);

Cost = (1-R);

% if Cost > 1
%     Cost = 9999;
% end

end
