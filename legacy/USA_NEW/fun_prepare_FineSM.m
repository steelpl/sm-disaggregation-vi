function fun_prepare_FineSM(RES,stnIdx, scc,allInform,inputVI,inputPara,outputFolder)

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'MED') == 1
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1
    cellSizeTobe = 0.01; % in degree
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);
p = noCells^2;

ROW = scc(stnIdx,1);
COL = scc(stnIdx,2);

name_stn = allInform{ROW == cell2mat(allInform(:,7)) &...
    COL == cell2mat(allInform(:,8)),2};

disp(['ROW_',num2str(ROW),'_COL_',num2str(COL), ' / ',name_stn, ' / in progress']);

% Loading datasets
load(['THETA_S_',RES,'.mat'])

fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);

load(['NDVI_COA','\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']); % 'Coarse VI 'vi_daily'
vi_coarse_stn = vi_daily; vi_daily; vi_coarse_stn = vi_coarse_stn(:);

load([inputVI,'\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']); % Fine VI 'vi_daily'
vi_fine = vi_daily;

load([inputPara,'\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']); % 'para_all'
opt_decay = para_all.alpha; opt_k = para_all.wsize; LP_coarse = para_all.L;

row_start = (ROW-1)*noCells+1; row_end = ROW*noCells;
col_start = (COL-1)*noCells+1; col_end = COL*noCells;

maxSM_all_temp = maxSM_all(row_start:row_end, col_start:col_end);

t = 1;
sm_disaggregated = single(NaN(noCells,noCells,noSteps+opt_k));
for com_date = startDate_pro_idx-opt_k:endDate_pro_idx
    tic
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
    toc
end

sm_disaggregated(:,:,1:opt_k) = [];

save_filename = [outputFolder,'/',...
    'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
save(save_filename,'sm_disaggregated','-v7.3');


end

