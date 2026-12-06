% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare coarse SM data (AMSR-E) and disaggregated SM

% clear; close all; clc;
% 
% a = 41.00; b = 41.75;
% c = -5.75; d = -5.00;
% 
% row_start = (90-b)/0.25+1;
% row_end = (90-a)/0.25;
% 
% col_start = (180+c)/0.25+1;
% col_end = (180+d)/0.25;
% 
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% % tc_crop = tc(row_start:row_end, col_start:col_end);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% % wf_crop = wf(row_start:row_end, col_start:col_end);
% 
% sinceDate =datenum('1970-01-01 00:00:00','yyyy-mm-dd HH:MM:SS');
% 
% % To make the list of date from date to date
% from_year = 2001; to_year = 2020;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% % Start date of timeseries
% startDate = 20090101; % Input Start Date
% startInd = find(startDate == date_list(:,1));
% 
% % End date of timeseries
% endDate = 20111231; % Input End Date
% endInd = find(endDate == date_list(:,1));
% 
% inputFolder='D:\02.Modified\ESA CCI SM'; % input folder
% 
% sm_all = single(NaN(720,1440,endInd-startInd+1));
% obstime_all = single(NaN(720,1440,endInd-startInd+1));
% 
% k = 1;
% for i = startInd:endInd
%     yearmmdd = date_list(i,1); % Number
%     yyyymmdd=num2str(yearmmdd); % String    
%     disp(yyyymmdd);    
%     
%     load([inputFolder,'\','ESA_CCI_SM_',yyyymmdd,'.mat']);
%     
%     sm_all(:,:,k) = single(sm);        
%     obstime_all(:,:,k) = single(obstime);        
%     
%     k = k+1;
%     
% end
% 
% sm_crop = sm_all(row_start:row_end,col_start:col_end,:);
% save_filename = 'SM_COA_daily.mat';
% save(save_filename,'sm_crop','-v7.3');
% 
% obstime_crop_temp = obstime_all(row_start:row_end,col_start:col_end,:);
% obstime_crop = single(NaN(size(obstime_crop_temp)));
% for k = 1:size(obstime_crop,3)
%     tic
%     tempDS = NaN(3,3);
%     for i = 1:size(obstime_crop,1)
%         for j = 1:size(obstime_crop,2)
%             
%             temp_obstime = obstime_crop_temp(i,j,k);
%             try
%                 tempDS(i,j) = addtodate(sinceDate,temp_obstime, 'day');
%             catch
%             end            
%             
%         end
%     end
%     toc
%     
%     try
%     disp(datestr(nanmean(tempDS(:)), 'yyyy-mm-dd HH:MM:SS'))
%     catch
%     end
%     
%     obstime_crop(:,:,k) = tempDS;
%     
% end
% 
% save_filename = 'OBSTIME_COA_daily.mat';
% save(save_filename,'obstime_crop','-v7.3');



% clear; close all; clc;
% 
% a = 41.00; b = 41.75;
% c = -5.75; d = -5.00;
% 
% row_start = (90-b)/0.25+1;
% row_end = (90-a)/0.25;
% 
% col_start = (180+c)/0.25+1;
% col_end = (180+d)/0.25;
% 
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc_crop = tc(row_start:row_end, col_start:col_end);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf_crop = wf(row_start:row_end, col_start:col_end);
% 
% % To make the list of date from date to date
% from_year = 2009; to_year = 2011;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% % Start date of timeseries
% startDate = 20091201; % Input Start Date
% startInd = find(startDate == date_list(:,1));
% 
% % End date of timeseries
% endDate = 20101231; % Input End Date
% endInd = find(endDate == date_list(:,1));
% 
% inputFolder='AMSR-E\D'; % input folder DSC
% 
% sm = single(NaN*ones(720,1440,endInd-startInd+1));
% lst_all = single(NaN*ones(720,1440,endInd-startInd+1));
% od6_all = single(NaN*ones(720,1440,endInd-startInd+1));
% tc_all = single(NaN*ones(720,1440,endInd-startInd+1));
% wf_all = single(NaN*ones(720,1440,endInd-startInd+1));
% k = 1;
% 
% for i = startInd:endInd
%     yearmmdd = date_list(i,1); % Number
%     yyyymmdd=num2str(yearmmdd); % String
%     
%     disp(yyyymmdd);
%     
%     eval(['inputPath=''',inputFolder,'\','LPRM_AMSR-E_',yyyymmdd,...
%         '.mat',''';']);
%     
%     load(inputPath);
%     
%     tempsm = sm6;
%     tempsm(od6>0.8 | lst < 273.15 | tc>10 | wf>10) = NaN;
%     
%     sm(:,:,k) = single(tempsm);
%     lst_all(:,:,k) = single(lst);
%     od6_all(:,:,k) = single(od6);
%     tc_all(:,:,k) = single(tc);
%     wf_all(:,:,k) = single(wf);
%     
%     k = k+1;
%     
% end
% 
% warning('off','all')
% sm = smoothn(sm,10^-6, 'robust');
% 
% sm_crop = sm(row_start:row_end,col_start:col_end,:);
% lst_crop = lst_all(row_start:row_end,col_start:col_end,:);
% od6_crop = od6_all(row_start:row_end,col_start:col_end,:);
% tc_crop = tc_all(row_start:row_end,col_start:col_end,:);
% wf_crop = wf_all(row_start:row_end,col_start:col_end,:);
% 
% sm_crop(sm_crop<0 | lst_crop <273.15 | od6_crop >0.8 | tc_crop > 10 | wf_crop>10) = NaN;
% 
% save_filename = 'SM_COA_daily.mat';
% save(save_filename,'sm_crop','-v7.3');
% 
% save_filename = 'LST_COA_daily.mat';
% save(save_filename,'lst_crop','-v7.3');
% 
% save_filename = 'OD6_COA_daily.mat';
% save(save_filename,'od6_crop','-v7.3');

%% Disaggregating SM using NDVI

clear; close all; clc;

cbr = cbrewer('div', 'RdYlBu', 20);

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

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

sm_disaggregated = single(NaN(size(vi_fine,1),size(vi_fine,2),noSteps));

% load('LP_coarse_all.mat')
% load('opt_decay_all.mat')
% load('opt_k_all.mat')
% load('maxFit_all.mat')

opt_decay_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
opt_k_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
LP_coarse_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
maxFit_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
for ROW = 1:size(sm_coarse,1)
    for COL = 1:size(sm_coarse,2)
                       
        vi_coarse_stn = vi_coarse(ROW, COL,:); vi_coarse_stn = vi_coarse_stn(:);
        sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);
        
%         opt_decay = opt_decay_all(ROW,COL);
%         opt_k = opt_k_all(ROW,COL);
%         LP_coarse = LP_coarse_all(ROW,COL);
%         maxFit = maxFit_all(ROW,COL);
        [opt_decay,opt_k,LP_coarse,maxFit,~] = fun_opt_K(10,vi_coarse_stn,sm_coarse_stn,0);
        
        opt_decay_all(ROW,COL) = opt_decay;
        opt_k_all(ROW,COL) = opt_k;
        LP_coarse_all(ROW,COL) = LP_coarse;
        maxFit_all(ROW,COL) = maxFit;
        
        row_start = (ROW-1)*noCells+1; row_end = ROW*noCells;
        col_start = (COL-1)*noCells+1; col_end = COL*noCells;
        
        vi_fine_temp = vi_fine(row_start:row_end, col_start:col_end,:);
        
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
                    
                    temp_sm_fine_vi = single(sm_coarse_stn(com_date,1)*ones(noCells,noCells));
%                     noObs = sum(~isnan(tempvi(:)));
%                     temp_sm_fine_vi = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
                    
                    temp_sm_fine = single(NaN(noCells,noCells));
                    for row = 1:noCells
                        for col = 1:noCells
                            
                            % delta vegetation
                            delta_VI = vi_fine_temp(row,col, t) - vi_fine_temp(row,col, t-1);
                            
                            % Previous time step i = t-opt_k : t-1
                            tempSM_fine1 = sm_fine_stn(row,col, t-opt_k:t-1); tempSM_fine1 = tempSM_fine1(:);
                            weight_1 = [];
                            for j = 1:size(tempSM_fine1,1)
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
                        while a2 < 0 || a2 > 0.99
                            temp_sm_fine = (temp_sm_fine -  nanmean(temp_sm_fine(:))) +...
                                sm_coarse_stn(com_date,1);
                            temp_sm_fine(temp_sm_fine<0 | temp_sm_fine>0.99) = NaN;
                            
%                             try
%                                 temp_sm_fine=knnimpute(temp_sm_fine);
%                             catch
%                             end
                            
                            a1 = nanmean(temp_sm_fine(:)); b1 = sum(~isnan(temp_sm_fine(:)));
                            a2 =  ((sm_coarse_stn(com_date,1)*p)-a1*b1)/(p-b1);
                            
                            if isnan(a2) == 1 || isinf(a2) == 1
                                break
                                
                            elseif  a2 >=0 && a2<= 0.99
                                break
                                
                            end
                            
                            if a2 < 0
                                temp_sm_fine = temp_sm_fine - 0.001;
                                
                            elseif a2 > 0.99
                                temp_sm_fine = temp_sm_fine + 0.001;
                                
                            end
                            
                        end
                        
                        if isnan(a2) ~= 1 && isinf(a2) ~= 1 && a2 >=0 && a2 <= 0.99
                            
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

save_filename = 'opt_decay_all.mat';
save(save_filename,'opt_decay_all','-v7.3');

save_filename = 'opt_k_all.mat';
save(save_filename,'opt_k_all','-v7.3');

save_filename = 'LP_coarse_all.mat';
save(save_filename,'LP_coarse_all','-v7.3');

save_filename = 'maxFit_all.mat';
save(save_filename,'maxFit_all','-v7.3');

%% Filtering

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

cellSizeCoarse = 0.25; % in degree    
if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end


a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

ROW_start = (90-b)/0.25+1;
ROW_end = (90-a)/0.25;

COL_start = (180+c)/0.25+1;
COL_end = (180+d)/0.25;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(ROW_start:ROW_end, COL_start:COL_end);
tc_fine =  imresize(tc, cellSizeCoarse/cellSizeTobe, 'nearest');
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(ROW_start:ROW_end, COL_start:COL_end);
wf_fine =  imresize(wf, cellSizeCoarse/cellSizeTobe, 'nearest');

cbr = cbrewer('div', 'RdYlBu', 20);

load('SM_COA_daily.mat')

kk = startDate_pro_idx;
for i = 1:size(sm_disaggregated,3)
    temp_sm = sm_disaggregated(:,:,i);    
    temp_sm(tc_fine > 10 | wf_fine > 10) = NaN;
    
    % 2D smoothing
    G = sm_crop(:,:,kk);
    G(tc > 10 | wf > 10) = NaN;
    G = imresize(G, cellSizeCoarse/cellSizeTobe, 'nearest');
    temp_sm_filtered_1 = imguidedfilter(temp_sm,G);
    
    G = sm_crop(:,:,kk);
    G(tc > 10 | wf > 10) = NaN;
    G = imresize(G, cellSizeCoarse/cellSizeTobe, 'bilinear');
    temp_sm_filtered_2 = imguidedfilter(temp_sm,G); 
    
    temp_sm_filtered_3 = imfilter(temp_sm,fspecial('average',3));       
    
%     % Test plotting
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
    
    sm_fine_ORI(:,:,i) = temp_sm;
    sm_fine_GNE(:,:,i) = temp_sm_filtered_1;
    sm_fine_GBI(:,:,i) = temp_sm_filtered_2;
    sm_fine_BOX(:,:,i) = temp_sm_filtered_3;

    kk = kk + 1;
end

save_filename = ['SM_',RES,'_daily_ORI.mat'];
save(save_filename,'sm_fine_ORI','-v7.3');

save_filename = ['SM_',RES,'_daily_GNE.mat']; % Guided filtering with 'nearest'
save(save_filename,'sm_fine_GNE','-v7.3');

save_filename = ['SM_',RES,'_daily_GBI.mat']; % Guided filtering with 'bilinear'
save(save_filename,'sm_fine_GBI','-v7.3');

save_filename = ['SM_',RES,'_daily_BOX.mat']; % filtering with box averaging
save(save_filename,'sm_fine_BOX','-v7.3');

%% Making movie file of fine SM
cbr = cbrewer('div', 'RdYlBu', 20);

writerObj = VideoWriter(['SM_',RES,'_daily_smoothen.avi']);
writerObj.FrameRate = 5;
open(writerObj);

for i = 1:size(sm_fine_ORI,3)
    
    subplot(2,2,1)
    imagesc(sm_fine_ORI(:,:,i));    
    colormap(cbr)    
    caxis([0 1])
    colorbar('YTick',0:0.2:1);    
    axis square
    title('Original')
    
    subplot(2,2,2)
    imagesc(sm_fine_GNE(:,:,i));    
    colormap(cbr)    
    caxis([0 1])
    colorbar('YTick',0:0.2:1);    
    axis square
    title('GF with Nearest')
    
    subplot(2,2,3)
    imagesc(sm_fine_GBI(:,:,i));    
    colormap(cbr)    
    caxis([0 1])
    colorbar('YTick',0:0.2:1);    
    axis square
    title('GF with Bilinear')
    
    subplot(2,2,4)
    imagesc(sm_fine_BOX(:,:,i));    
    colormap(cbr)    
    caxis([0 1])
    colorbar('YTick',0:0.2:1);    
    axis square
    title('Box averaging')    
    
    set(gca,'nextplot','replacechildren');
    set(gcf,'Renderer','zbuffer');
    
    frame = getframe(gcf);
    writeVideo(writerObj,frame);
    
end

close(writerObj);