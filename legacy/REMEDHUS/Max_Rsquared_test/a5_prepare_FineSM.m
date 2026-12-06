% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to disaggregate coarse SM using NDVI

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
CNT = '_USA'; % '_CONST', '_USA', or []

load(['THETA_S_',RES,'.mat']) % 'maxSM_all': Saturation moisture

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'MED') == 1
    cellSizeTobe = 0.05; % in degree    
    
elseif strcmp(RES,'FINE') == 1
    cellSizeTobe = 0.01; % in degree    
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);
p = noCells^2;

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

% Load datasets
fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = 'NDVI_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = ['NDVI_',RES,'_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);

if strcmp(CNT,'_CONST') == 1
    load(['Results_REMEDHUS_',RES,'.mat']) % Dataset_all
    para_all.alpha = median(cell2mat(Dataset_all(:,19)),'omitnan');
    para_all.wsize = median(cell2mat(Dataset_all(:,20)),'omitnan');    
    para_all.L = median(cell2mat(Dataset_all(:,22)),'omitnan');
    para_all.I = median(cell2mat(Dataset_all(:,36)),'omitnan');
    
%     para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
%     para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));    
%     para_all.L = nanmean(cell2mat(Dataset_all(:,22)));
%     para_all.I = nanmean(cell2mat(Dataset_all(:,36)));
    
elseif strcmp(CNT,'_USA') == 1
    load('Results_MED_USA.mat')
    para_all.alpha = median(cell2mat(Dataset_all(:,19)),'omitnan');
    para_all.wsize = median(cell2mat(Dataset_all(:,20)),'omitnan');
    para_all.L = median(cell2mat(Dataset_all(:,22)),'omitnan');
    para_all.I = median(cell2mat(Dataset_all(:,36)),'omitnan');
        
%     para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
%     para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));
%     para_all.L = nanmean(cell2mat(Dataset_all(:,22)));
%     para_all.I = nanmean(cell2mat(Dataset_all(:,36)));
    
else % using optimal parameters
    load('opt_decay_all.mat'); load('opt_k_all.mat');
    load('LP_coarse_all.mat'); 
%     load('maxFit_all.mat')
    load('I_all.mat')
    
end

sm_disaggregated = single(NaN(size(vi_fine,1),size(vi_fine,2),noSteps));
for ROW = 1:size(sm_coarse,1)
    for COL = 1:size(sm_coarse,2)
        vi_coarse_stn = vi_coarse(ROW, COL,:); vi_coarse_stn = vi_coarse_stn(:);
        sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);
        
        if isempty(CNT) == 1 % using optimal parameters
            opt_decay = opt_decay_all(ROW,COL);
            opt_k = opt_k_all(ROW,COL);
            LP_coarse = LP_coarse_all(ROW,COL);
            %         maxFit = maxFit_all(ROW,COL);
            
        else
            opt_decay = para_all.alpha;
            opt_k = para_all.wsize;
            LP_coarse = para_all.L;
            
        end            
        
        row_start = (ROW-1)*noCells+1; row_end = ROW*noCells;
        col_start = (COL-1)*noCells+1; col_end = COL*noCells;
        
        vi_fine_temp = vi_fine(row_start:row_end, col_start:col_end,:);        
        maxSM_all_temp = maxSM_all(row_start:row_end, col_start:col_end);
        
        t = 1;
        sm_fine_stn = single(NaN(noCells,noCells,noSteps+opt_k));
        for com_date = startDate_pro_idx-opt_k:endDate_pro_idx
            tic
            tempvi = vi_fine_temp(:,:,com_date);
            noObs = sum(~isnan(tempvi(:)));
            tempvi = (noObs*vi_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
            
            if t <= opt_k && isnan(sm_coarse_stn(com_date,1)) ~= 1 % for warming-up period
                noObs = sum(~isnan(tempvi(:)));
                sm_fine_stn(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
                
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
                            delta_VI = vi_fine_temp(row,col, t) - vi_fine_temp(row,col, t-1);
                            
                            % Previous time step i = t-opt_k : t-1
                            tempSM_fine1 = sm_fine_stn(row,col, t-opt_k:t-1); tempSM_fine1 = tempSM_fine1(:);
                            weight_1 = [];
                            for j = 1:size(tempSM_fine1,1)
%                                 weight_1 = [weight_1; exp(-opt_decay*(size(tempSM_fine1,1) - j))];
                                weight_1 = [weight_1;opt_decay^(size(tempSM_fine1, 1) - j)];
                                
                            end
                            
                            data_all1 = [weight_1.*tempSM_fine1,weight_1]; % weighted SM, weight
                            [any_nan_rows, ~] = find(isnan(data_all1));
                            data_all1(any_nan_rows,:) = [];
                            avg_tempSM_fine1 =sum(data_all1(:,1))/sum(data_all1(:,2));
                            
                            % Present time step i = t-k+1 : t
                            tempSM_fine2 = sm_fine_stn(row,col, t-opt_k+1:t); tempSM_fine2 = tempSM_fine2(:);
                            weight_2 = [];
                            for j = 1:size(tempSM_fine2,1)
%                                 weight_2 = [weight_2; exp(-opt_decay*(size(tempSM_fine2,1) - j))];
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
                sm_fine_stn(:,:,t) = temp_sm_fine;
            end
            
            t = t + 1;
            toc
        end
        
        sm_fine_stn(:,:,1:opt_k) = [];
        sm_disaggregated(row_start:row_end, col_start:col_end,:) = sm_fine_stn;
        
    end
end

sm_fine_ORI = sm_disaggregated;

save_filename = ['SM_',RES,'_daily_ORI',CNT,'.mat'];
save(save_filename,'sm_fine_ORI','-v7.3');

%% Filtering disaggregated SM images

% clear; close all; clc;

% RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'MED') == 1
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1
    cellSizeTobe = 0.01; % in degree
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries

load(['SM_',RES,'_daily_ORI',CNT,'.mat']);
sm_disaggregated = sm_fine_ORI;

a = 41.00; b = 41.75; % latitude limits
c = -5.75; d = -5.00; % longitude limits

ROW_start = (90-b)/cellSizeCoarse+1; ROW_end = (90-a)/cellSizeCoarse;
COL_start = (180+c)/cellSizeCoarse+1; COL_end = (180+d)/cellSizeCoarse;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(ROW_start:ROW_end, COL_start:COL_end);
tc_dis =  imresize(tc, cellSizeRatio, 'nearest');
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(ROW_start:ROW_end, COL_start:COL_end);
wf_dis =  imresize(wf, cellSizeRatio, 'nearest');

for i = 1:size(sm_disaggregated,3)
    temp_sm = sm_disaggregated(:,:,i);
    temp_sm(tc_dis > 10 | wf_dis > 10) = NaN;
    
    % 2D smoothing
    temp_sm_filtered_1 = imguidedfilter(temp_sm);
    temp_sm_filtered_2 = imguidedfilter(temp_sm,'NeighborhoodSize',[2 2]);
    temp_sm_filtered_3 = imfilter(temp_sm,fspecial('average',2));
    temp_sm_filtered_4 = imfilter(temp_sm,fspecial('disk',1));
    
    %     % Test plotting
    %     cbr = cbrewer('div', 'RdYlBu', 20);
    %     subplot(2,2,1)
    %     imagesc(temp_sm)
    %     colormap(cbr)
    %     title('Original')
    %
    %     subplot(2,2,2)
    %     imagesc(temp_sm_filtered_1)
    %     colormap(cbr)
    %     title('GF with Nearest')
    %
    %     subplot(2,2,3)
    %     imagesc(temp_sm_filtered_2)
    %     colormap(cbr)
    %     title('GF with Bilinear')
    %
    %     subplot(2,2,4)
    %     imagesc(temp_sm_filtered_3)
    %     colormap(cbr)
    %     title('Box averaging')
    
    sm_fine_GNE(:,:,i) = temp_sm_filtered_1;
    sm_fine_GBI(:,:,i) = temp_sm_filtered_2;
    sm_fine_BOX(:,:,i) = temp_sm_filtered_3;
    sm_fine_TEST(:,:,i) = temp_sm_filtered_4;
    
end

save_filename = ['SM_',RES,'_daily_GNE',CNT,'.mat']; % Guided filtering with 'nearest'
save(save_filename,'sm_fine_GNE','-v7.3');

save_filename = ['SM_',RES,'_daily_GBI',CNT,'.mat']; % Guided filtering with 'bilinear'
save(save_filename,'sm_fine_GBI','-v7.3');

save_filename = ['SM_',RES,'_daily_BOX',CNT,'.mat']; % filtering with box averaging
save(save_filename,'sm_fine_BOX','-v7.3');

save_filename = ['SM_',RES,'_daily_TEST',CNT,'.mat']; % filtering with box averaging
save(save_filename,'sm_fine_TEST','-v7.3');

%% Making movie file of fine SM

% cbr = cbrewer('div', 'RdYlBu', 20);
%
% writerObj = VideoWriter(['SM_',RES,'_daily_smoothen.avi']);
% writerObj.FrameRate = 5;
% open(writerObj);
%
% for i = 1:size(sm_fine_ORI,3)
%
%     subplot(2,2,1)
%     imagesc(sm_fine_ORI(:,:,i));
%     colormap(cbr)
%     caxis([0 1])
%     colorbar('YTick',0:0.2:1);
%     axis square
%     title('Original')
%
%     subplot(2,2,2)
%     imagesc(sm_fine_GNE(:,:,i));
%     colormap(cbr)
%     caxis([0 1])
%     colorbar('YTick',0:0.2:1);
%     axis square
%     title('GF with Nearest')
%
%     subplot(2,2,3)
%     imagesc(sm_fine_GBI(:,:,i));
%     colormap(cbr)
%     caxis([0 1])
%     colorbar('YTick',0:0.2:1);
%     axis square
%     title('GF with Bilinear')
%
%     subplot(2,2,4)
%     imagesc(sm_fine_BOX(:,:,i));
%     colormap(cbr)
%     caxis([0 1])
%     colorbar('YTick',0:0.2:1);
%     axis square
%     title('Box averaging')
%
%     set(gca,'nextplot','replacechildren');
%     set(gcf,'Renderer','zbuffer');
%
%     frame = getframe(gcf);
%     writeVideo(writerObj,frame);
%
% end
%
% close(writerObj);