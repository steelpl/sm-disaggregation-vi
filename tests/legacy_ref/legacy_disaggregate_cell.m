function sm_disaggregated = legacy_disaggregate_cell(sm_coarse_stn, vi_coarse_stn, vi_fine, ...
    maxSM_all_temp, opt_decay, opt_k, LP_coarse, startDate_pro_idx, endDate_pro_idx)
% Body = VERBATIM lines 54-193 of legacy/USA_NEW/fun_prepare_FineSM.m (file I/O removed,
% tic/toc kept). Reference implementation for equivalence tests. Do not edit.
noCells = size(vi_fine,1);
p = noCells^2;
noSteps = endDate_pro_idx - startDate_pro_idx + 1;
t = 1;
sm_disaggregated = single(NaN(noCells,noCells,noSteps+opt_k));
for com_date = startDate_pro_idx-opt_k:endDate_pro_idx
    %tic
    tempvi = vi_fine(:,:,com_date);
    noObs = sum(~isnan(tempvi(:)));
    tempvi = (noObs*vi_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
    
    if t <= opt_k && isnan(sm_coarse_stn(com_date,1)) ~= 1 % for warming-up period
        noObs = sum(~isnan(tempvi(:)));
        sm_disaggregated(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
        
    elseif t > opt_k  && isnan(sm_coarse_stn(com_date,1)) ~= 1 % after warming-up period
        tempSM_coarse = sm_coarse_stn(com_date-opt_k+1:com_date,1);
        [~,~,ci,~] = ttest(tempSM_coarse(:));
        interval_coarse = (ci(2)-ci(1))/2;
        
        firstSM_coarse = sm_coarse_stn(com_date-opt_k,1);
        
        if interval_coarse > 0.2 ||  isnan(LP_coarse) == 1 || ...
                isnan(opt_decay) == 1 || isnan(opt_k) == 1 || ...
                isnan(firstSM_coarse) == 1
            noObs = sum(~isnan(tempvi(:)));
            temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
            
        else
            
            %                     temp_sm_fine_vi = single(sm_coarse_stn(com_date,1)*ones(noCells,noCells));
            noObs = sum(~isnan(tempvi(:)));
            temp_sm_fine_vi = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
            
            temp_sm_fine = single(NaN(noCells,noCells));
            for row = 1:noCells
                for col = 1:noCells
                    maxSM = maxSM_all_temp(row, col);
                    % Delta vegetation
                    delta_VI = vi_fine(row,col, t) - vi_fine(row,col, t-1);
                    
                    % Previous time step i = t-opt_k : t-1
                    tempSM_fine1 = sm_disaggregated(row,col, t-opt_k:t-1); tempSM_fine1 = tempSM_fine1(:);
                    weight_1 = [];
                    for j = 1:size(tempSM_fine1,1)
                        %                             weight_1 = [weight_1; exp(-opt_decay*(size(tempSM_fine1,1) - j))];
                        weight_1 = [weight_1;opt_decay^(size(tempSM_fine1, 1) - j)];
                        
                    end
                    
                    data_all1 = [weight_1.*tempSM_fine1,weight_1]; % weighted SM, weight
                    [any_nan_rows, ~] = find(isnan(data_all1));
                    data_all1(any_nan_rows,:) = [];
                    avg_tempSM_fine1 =sum(data_all1(:,1))/sum(data_all1(:,2));
                    
                    % Present time step i = t-k+1 : t
                    tempSM_fine2 = sm_disaggregated(row,col, t-opt_k+1:t); tempSM_fine2 = tempSM_fine2(:);
                    weight_2 = [];
                    for j = 1:size(tempSM_fine2,1)
                        %                             weight_2 = [weight_2; exp(-opt_decay*(size(tempSM_fine2,1) - j))];
                        weight_2 = [weight_2;opt_decay^(size(tempSM_fine2, 1) - j)];
                        
                    end
                    
                    data_all2 = [weight_2.*tempSM_fine2,weight_2]; % weighted SM, weight
                    [any_nan_rows, ~] = find(isnan(data_all2));
                    data_all2(any_nan_rows,:) = [];
                    sum_weight = sum(data_all2(:,2)) + 1;
                    sum_weiSM = sum(data_all2(:,1));
                    
                    if avg_tempSM_fine1 >= 0 &&...
                            isnan(tempSM_fine1(1)) ~= 1 &&...
                            sum_weight > 1 && sum_weiSM > 0
                        
                        temp_sm_fine(row,col) =...
                            sum_weight*(LP_coarse*delta_VI+avg_tempSM_fine1) - sum_weiSM;
                        
                    end
                    
                end
            end
            
            % Bias correction
            diff_meanSM = 9999;
            count = 0;
            while diff_meanSM > 0.0001
                
                a2 = - 9999;
                while a2 < 0 || a2 > maxSM
                    
                    temp_sm_fine = (temp_sm_fine -  nanmean(temp_sm_fine(:))) +...
                        sm_coarse_stn(com_date,1);
                    temp_sm_fine(temp_sm_fine<0 | temp_sm_fine>maxSM) = NaN;
                    
                    a1 = nanmean(temp_sm_fine(:)); b1 = sum(~isnan(temp_sm_fine(:)));
                    a2 =  ((sm_coarse_stn(com_date,1)*p)-a1*b1)/(p-b1);
                    
                    if isnan(a2) == 1 || isinf(a2) == 1
                        break
                        
                    elseif  a2 >=0 && a2<= maxSM
                        break
                        
                    end
                    
                    if a2 < 0
                        temp_sm_fine = temp_sm_fine - 0.001;
                        
                    elseif a2 > maxSM
                        temp_sm_fine = temp_sm_fine + 0.001;
                        
                    end
                    
                end
                
                if isnan(a2) ~= 1 && isinf(a2) ~= 1 && a2 >=0 && a2 <= maxSM
                    temp_sm_fine_vi(~isnan(temp_sm_fine)) = NaN;
                    temp_sm_fine_vi = (temp_sm_fine_vi -  nanmean(temp_sm_fine_vi(:))) + a2;
                    
                end
                
                temp_sm_fine(isnan(temp_sm_fine)) = temp_sm_fine_vi(isnan(temp_sm_fine));
                
                diff_meanSM = ...
                    abs(nanmean(temp_sm_fine(:)) - sm_coarse_stn(com_date,1));
                
                count = count +1;
                
                if count > 100
                    break
                    
                end
            end
        end
        %                 imagesc(temp_sm_fine); colorbar; caxis([0,1]);
        sm_disaggregated(:,:,t) = temp_sm_fine;
    end
    
    t = t + 1;
    %toc
end

sm_disaggregated(:,:,1:opt_k) = [];

end
