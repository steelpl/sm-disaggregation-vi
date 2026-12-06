% Scriped by : Seokhyeon Kim
% Date : 25-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

minObs = 100;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle
CNT = [];%'_CONST';%'_CONST';% '_CONST'; % '_CONST' or []

load(['THETA_S_',RES,'.mat']) % 'maxSM_all': Saturation moisture

if isempty(CNT) == 1
    inputPara = [VI,'_PARA'];
    
else
    load(['Results_',RES,'.mat']) % Dataset_all
    para_all.alpha = median(cell2mat(Dataset_all(:,19)),'omitnan');
    para_all.wsize = median(cell2mat(Dataset_all(:,20)),'omitnan');
    para_all.L = median(cell2mat(Dataset_all(:,22)),'omitnan');
    para_all.InterC = median(cell2mat(Dataset_all(:,36)),'omitnan');
    
%     para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
%     para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));
%     para_all.L = nanmean(cell2mat(Dataset_all(:,22)));
%     para_all.InterC = nanmean(cell2mat(Dataset_all(:,36)));
    
end    

inputVI = [VI,'_',RES];
inputVI_COA = [VI,'_COA'];
inputSM = ['SM_',RES,'_',VI,CNT]; % output folder

load('IN_SITU_STN_INFORMATION.mat')
% station_indices_coa = cell2mat(inform_stn_all(:,7:8));
% station_indices_coa = unique(station_indices_coa,'rows');

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'MED') == 1
    cellSizeTobe = 0.05; % in degree
    rn = 9; cn  = 10;
    station_indices = cell2mat(inform_stn_all(:,9:10));
    
elseif strcmp(RES,'FINE') == 1
    cellSizeTobe = 0.01; % in degree
    rn = 11; cn  = 12;
    station_indices = cell2mat(inform_stn_all(:,11:12));
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);
station_indices = unique(station_indices,'rows');

a = 24.25; b = 49.50; % Latitude boundary
c = -125.00; d = -66.75; % Longitude boundary

ROW_start = (90-b)/0.25+1; ROW_end = (90-a)/0.25;
COL_start = (180+c)/0.25+1; COL_end = (180+d)/0.25;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(ROW_start:ROW_end, COL_start:COL_end);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(ROW_start:ROW_end, COL_start:COL_end);

load('OBSTIME_COA_daily.mat')

fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

Dataset_all ={};
Networks_all = {};
for stationIdx = 1:size(station_indices,1)
    
    row = station_indices(stationIdx,1);
    col = station_indices(stationIdx,2);
    
    maxSM_stn1 = maxSM_all(row,col); % from pre-calculated table
    
    stnIdxOri = find(row == cell2mat(inform_stn_all(:,rn)) &...
        col == cell2mat(inform_stn_all(:,cn)));
    
    ROW = inform_stn_all{stnIdxOri,7};
    COL = inform_stn_all{stnIdxOri,8};
    
    tc_stn = tc(ROW,COL);
    wf_stn = wf(ROW,COL);
    
    % Grid date number
    data_datenum = obstime_crop(ROW,COL,:);
    data_datenum = data_datenum(:);
    
    if isnan(data_datenum(1,1)) == 1
        data_datenum(1,1) = datenum(num2str(startDate),'yyyymmdd');        
        
    end
    
    if isnan(data_datenum(end,1)) == 1
        data_datenum(end,1) = datenum(num2str(endDate),'yyyymmdd');        
        
    end
    
    nanx = isnan(data_datenum);
    t = 1:numel(data_datenum);
    data_datenum(nanx) = interp1(t(~nanx), data_datenum(~nanx), t(nanx));    
    data_datenum(1:startDate_pro_idx-1,:) = [];
    
    sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);
    sm_coarse_raw_stn = sm_coarse_stn;
    sm_coarse_stn(1:startDate_pro_idx-1,:) = [];
    
    Cv_sm = nanstd(sm_coarse_raw_stn)/nanmean(sm_coarse_raw_stn);
    mean_sm = nanmean(sm_coarse_raw_stn);
    
    fullPath = [inputVI,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
    load(fullPath); var_name = whos('-file',fullPath);
    var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);
    vi_fine(:,:,1:startDate_pro_idx-1) = [];
    
    if isempty(CNT) == 1
        load([inputPara,'\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']); % 'para_all'
        opt_decay = para_all.alpha; opt_k = para_all.wsize;
        LP_coarse = para_all.L; maxFit = para_all.maxFit;
        I = para_all.InterC;
        
        fullPath = [inputVI_COA,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vi_coa = ',var_name,';']); eval(['clear ',var_name,';']);
        vi_coa = vi_coa(:);
        
%         Cv_vi = nanstd(vi_coa);
        Cv_vi = nanstd(vi_coa)/nanmean(vi_coa);
        mean_vi = nanmean(vi_coa);
        
    else
        
        fullPath = [inputVI_COA,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vi_coa = ',var_name,';']); eval(['clear ',var_name,';']);
        vi_coa = vi_coa(:);        
        
%        Cv_vi = nanstd(vi_coa);
        Cv_vi = nanstd(vi_coa)/nanmean(vi_coa);
        mean_vi = nanmean(vi_coa);
        
%         vi_coa(1:startDate_pro_idx-1,:) = [];        
        
        opt_decay = para_all.alpha;
        opt_k = para_all.wsize;
        LP_coarse = para_all.L;
        I = para_all.InterC;
        
        avgsm = fun_waSM(sm_coarse_raw_stn,opt_decay,opt_k);
%         avgsm(1:startDate_pro_idx-1,:) = [];
%         avgsm(isnan(sm_coarse_stn)) = NaN;
        
        avgsm_hat = LP_coarse*vi_coa + I;
        
        SST = (avgsm - nanmean(avgsm));
        SST = nansum(SST.*SST);
        
        SSR = (avgsm - avgsm_hat);
        SSR = nansum(SSR.*SSR);
        
        maxFit = 1 - SSR/SST;
        
    end
    
    
    fullPath = [inputSM,'\','ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
    load(fullPath); var_name = whos('-file',fullPath);
    var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);
    
    % Averaging stations in one fine grid
    lat_stn_all = []; lon_stn_all = [];
    ele_stn_all = []; dth_stn_all = [];
    sm_insitu_stn_all = []; lst_insitu_stn_all = [];
    
    subIdx_1 = find(row == cell2mat(inform_stn_all(:,rn)) &...
        col == cell2mat(inform_stn_all(:,cn)));    
    
    for j = 1:size(subIdx_1,1)
        
        checkFileName = [inform_stn_all{subIdx_1(j,1), 2},'.mat'];
        fullPath = ['INSU_SM/',checkFileName];
        load(fullPath); % VAR
        
        if j == 1
            name_stn = VAR.Station{1, 1};
            
        end
        
        lat_stn_all = [lat_stn_all;VAR.Station{1, 2}];
        lon_stn_all = [lon_stn_all;VAR.Station{1, 3}];
        ele_stn_all = [ele_stn_all;VAR.Station{1, 4}];
        dth_stn_all = [dth_stn_all;VAR.Station{1, 5}];
        
        sm_insitu_stn_all = [sm_insitu_stn_all,VAR.SOILM];
        lst_insitu_stn_all = [lst_insitu_stn_all,VAR.TS+ 273.15];
        
    end
        
        lat_stn = nanmean(lat_stn_all);
        lon_stn = nanmean(lon_stn_all);
        ele_stn = nanmean(ele_stn_all);
        dth_stn = nanmean(dth_stn_all);
        
        [any_nan_rows, ~] = find(isnan(sm_insitu_stn_all));
        sm_insitu_stn_all(any_nan_rows,:) = NaN;
        sm_insitu_stn = nanmean(sm_insitu_stn_all,2);
        
        [any_nan_rows, ~] = find(isnan(lst_insitu_stn_all));
        lst_insitu_stn_all(any_nan_rows,:) = NaN;
        lst_insitu_stn = nanmean(lst_insitu_stn_all,2);
        % ====================================    
        
        checkFileName = [name_stn,'.mat'];
        fullPath = ['INSU_SM/',checkFileName];
        load(fullPath); % VAR
                        
        row_local = row - (ROW-1)*noCells;        
        col_local = col - (COL-1)*noCells;
        
        vi_fine_stn = vi_fine(row_local,col_local,:); vi_fine_stn = vi_fine_stn(:);
        sm_fine_stn = sm_fine(row_local,col_local,:); sm_fine_stn = sm_fine_stn(:);        
        
        if isnan(maxFit) ~= 1 && tc_stn < 10 && wf_stn < 10
            
            tempDataset = [data_datenum,sm_insitu_stn,sm_coarse_stn,sm_fine_stn,...
                lst_insitu_stn, vi_fine_stn];
            tempDataset_ori = tempDataset;
            [any_nan_rows, ~] = find(isnan(tempDataset(:,2:4)));
            tempDataset(any_nan_rows,2:4) = NaN;
            
            nr_nonnan = sum(~isnan(tempDataset(:,2)));
            
            % Station information
            formatSpec = '%s';
            Networks = textscan(name_stn, formatSpec,...
                'Delimiter', '_');
            Networks = Networks{1, 1}{1, 1};
            Networks_all = [Networks_all;Networks];
            
            sm_fine_all = sm_fine;
            
            try
                clay_stn = VAR.SOIL(1,2);
                sand_stn = VAR.SOIL(3,2);
                silt_stn = 100-(clay_stn+sand_stn);
                
                [SC_stn, ~, SCINT_stn] = soil_classification(sand_stn/100, clay_stn/100, 'usda',0);
                
                maxSM_stn2 = VAR.SOIL(4,2); % from ISMN
                
            catch
                clay_stn = NaN;
                sand_stn = NaN;
                silt_stn = NaN;
                SC_stn = NaN;
                SCINT_stn = NaN;
                
                maxSM_stn2 = NaN;
                
            end
            
            stn_inform = {ROW,COL,...
                name_stn, lat_stn,lon_stn,ele_stn,dth_stn};
            
            temp_sm_insitu = tempDataset(:,2); % 2: In-situ
            temp_sm_coarse = tempDataset(:,3); % 3: Coarse SM
            temp_sm_fine = tempDataset(:,4); % 4: Fine SM
            temp_lst_insitu = tempDataset(:,5); % 5: In-situ lst
            mean_lst_insitu  = nanmean(temp_lst_insitu);
            temp_vi_stn = tempDataset(:,6); % 6: Fine VI
            mean_vi_fine  = nanmean(temp_vi_stn);
            
            % Correlation coefficients
            [corr_coarse_ori,~] = corrcoef(tempDataset_ori(:,2), tempDataset_ori(:,3),'rows','pairwise');
            corr_coarse_ori = corr_coarse_ori(2,1);
            
            [corr_coarse,~] = corrcoef(temp_sm_insitu, temp_sm_coarse,'rows','pairwise');
            corr_coarse = corr_coarse(2,1);
            [corr_fine,~] = corrcoef(temp_sm_insitu, temp_sm_fine,'rows','pairwise');
            corr_fine = corr_fine(2,1);
            
            % RMSE
            RMSE_coarse = sqrt(nanmean((temp_sm_insitu - temp_sm_coarse).^2));
            RMSE_fine = sqrt(nanmean((temp_sm_insitu - temp_sm_fine).^2));
            
            % Bias
            bias_coarse = nanmean(temp_sm_coarse) - nanmean(temp_sm_insitu);
            bias_fine = nanmean(temp_sm_fine) - nanmean(temp_sm_insitu);
            
            % unbiased RMSE
            ubRMSE_coarse = sqrt(RMSE_coarse^2 - (bias_coarse)^2);
            ubRMSE_fine = sqrt(RMSE_fine^2 - (bias_fine)^2);
            
            % Slope of linear regression
            S_coarse = corr_coarse*nanstd(temp_sm_coarse)/nanstd(temp_sm_insitu);
            S_fine = corr_fine*nanstd(temp_sm_fine)/nanstd(temp_sm_insitu);
            
            % G_down (Merlin et al. (2015))
            G_effi  = (abs(1-S_coarse) - abs(1-S_fine))/(abs(1-S_coarse) + abs(1-S_fine));
            G_prec  = (abs(1-corr_coarse) - abs(1-corr_fine))/(abs(1-corr_coarse) + abs(1-corr_fine));
            G_accu = (abs(bias_coarse) - abs(bias_fine))/(abs(bias_coarse) + abs(bias_fine));
            
            G_down = (G_effi + G_prec + G_accu)/3;
            
            % Data temporal coverage (%)
            sm_coarse_ori = tempDataset_ori(:,3); % 3: Coarse SM
            data_percent = sum(~isnan(sm_coarse_ori ))/size(sm_coarse_ori,1)*100;
%             sm_fine_ori = tempDataset_ori(:,4); % 4: Fine SM
%             data_percent = sum(~isnan(sm_fine_ori ))/sum(~isnan(sm_coarse_ori ))*100;
            
            temp = [stn_inform,... % 1 to 7
                nr_nonnan,... % 8
                corr_coarse, corr_fine,... % 9 to 10
                RMSE_coarse, RMSE_fine,... % 11 to 12
                bias_coarse, bias_fine,...% 13 to 14
                ubRMSE_coarse, ubRMSE_fine,... % 15 to 16
                G_down, data_percent,...% 17 to 18
                opt_decay, opt_k, maxFit, LP_coarse,... % 19 to 22
                clay_stn,sand_stn,silt_stn,SC_stn,SCINT_stn,maxSM_stn1,maxSM_stn2,... % 23 to 29
                row,col,tc_stn,wf_stn,... % 30 to 33                
                tempDataset_ori,sm_fine_all,I,Cv_vi,Cv_sm,mean_vi, mean_sm]; % 34 to 36
            
            if nr_nonnan >= minObs && corr_coarse_ori > 0 %&& data_percent >= 50
                Dataset_all = [Dataset_all;temp];
                
            end
            
        end        
    
end

Dataset_all = sortrows(Dataset_all,1);

% station_coord_coa = cell2mat(Dataset_all(:,1:2));
% station_coord_coa_combined = unique(station_coord_coa,'rows');

save_filename = ['Results_',RES,CNT,'.mat'];
save(save_filename,'Dataset_all','-v7.3');% to be edited



% clear; close all; clc;
% 
% minObs = 100;
% 
% RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'
% VI = 'NDVI'; % Vagetation index to handle
% 
% load(['THETA_S_',RES,'.mat']) % 'maxSM_all': Saturation moisture
% inputPara = [VI,'_PARA'];
% inputVI = [VI,'_',RES];
% inputSM = ['SM_',RES,'_',VI]; % output folder
% 
% load('IN_SITU_STN_INFORMATION.mat')
% station_indices_coa = cell2mat(inform_stn_all(:,7:8));
% station_indices_coa = unique(station_indices_coa,'rows');
% 
% cellSizeCoarse = 0.25; % in degree
% if strcmp(RES,'MED') == 1
%     cellSizeTobe = 0.05; % in degree
%     rn = 9; cn  = 10;
%     %     station_coord = cell2mat(inform_stn_all(:,9:10));
%     
% elseif strcmp(RES,'FINE') == 1
%     cellSizeTobe = 0.01; % in degree
%     rn = 11; cn  = 12;
%     %     station_coord = cell2mat(inform_stn_all(:,11:12));
%     
% end
% cellSizeRatio =cellSizeCoarse/cellSizeTobe;
% noCells = round(cellSizeRatio);
% % station_coord_combined = unique(station_coord,'rows');
% 
% a = 24.25; b = 49.50; % Latitude boundary
% c = -125.00; d = -66.75; % Longitude boundary
% 
% ROW_start = (90-b)/0.25+1; ROW_end = (90-a)/0.25;
% COL_start = (180+c)/0.25+1; COL_end = (180+d)/0.25;
% 
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(ROW_start:ROW_end, COL_start:COL_end);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(ROW_start:ROW_end, COL_start:COL_end);
% 
% load('OBSTIME_COA_daily.mat')
% 
% fullPath = 'SM_COA_daily.mat';
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
% 
% date_list = FUN_GenDateList(2009, 2011);
% startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
% endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
% noSteps = endDate_pro_idx - startDate_pro_idx + 1;
% 
% Dataset_all ={};
% Networks_all = {};
% for stationIdx = 1:size(station_indices_coa,1)
%     
%     ROW = station_indices_coa(stationIdx,1);
%     COL = station_indices_coa(stationIdx,2);
%     
%     tc_stn = tc(ROW,COL);
%     wf_stn = wf(ROW,COL);
%     
%     % Grid date number
%     data_datenum = obstime_crop(ROW,COL,:);
%     data_datenum = data_datenum(:);
%     
%     if isnan(data_datenum(1,1)) == 1
%         data_datenum(1,1) = datenum(num2str(startDate),'yyyymmdd');
%         %         data_datenum(end,1) = data_datenum(end-1,1) + 1;
%         
%     end
%     
%     if isnan(data_datenum(end,1)) == 1
%         data_datenum(end,1) = datenum(num2str(endDate),'yyyymmdd');
%         %         data_datenum(end,1) = data_datenum(end-1,1) + 1;
%         
%     end
%     
%     nanx = isnan(data_datenum);
%     t = 1:numel(data_datenum);
%     data_datenum(nanx) = interp1(t(~nanx), data_datenum(~nanx), t(nanx));    
%     data_datenum(1:startDate_pro_idx-1,:) = [];
%     
%     sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);
%     sm_coarse_stn(1:startDate_pro_idx-1,:) = [];
%     
%     fullPath = [inputVI,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
%     load(fullPath); var_name = whos('-file',fullPath);
%     var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);
%     vi_fine(:,:,1:startDate_pro_idx-1) = [];
%     
%     load([inputPara,'\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']); % 'para_all'
%     opt_decay = para_all.alpha; opt_k = para_all.wsize;
%     LP_coarse = para_all.L; maxFit = para_all.maxFit;
%     
%     fullPath = [inputSM,'\','ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
%     load(fullPath); var_name = whos('-file',fullPath);
%     var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);
%     
%     subIdx_1 = find(ROW == cell2mat(inform_stn_all(:,7)) &...
%         COL == cell2mat(inform_stn_all(:,8)));    
%     subIdx_1 = cell2mat(inform_stn_all(subIdx_1,rn:cn));
%     subIdx_1 = unique(subIdx_1,'rows'); 
% %     disp(num2str(size(subIdx_1,1)))
%     for j = 1:size(subIdx_1,1)
%         
%         subIdx_1_temp = subIdx_1(j,:);
%         
%         subIdx_2 = find(subIdx_1_temp(1,1) == cell2mat(inform_stn_all(:,rn)) &...
%             subIdx_1_temp(1,2) == cell2mat(inform_stn_all(:,cn)));
%         
%         % Averaging stations in one fine grid
%         lat_stn_all = []; lon_stn_all = [];
%         ele_stn_all = []; dth_stn_all = [];        
%         sm_insitu_stn_all = []; lst_insitu_stn_all = [];   
%         
% %         disp(num2str(size(subIdx_2,1)))
%         
%         for k = 1:size(subIdx_2,1) 
%             
%             checkFileName = [inform_stn_all{subIdx_2(k,1), 2},'.mat'];
%             fullPath = ['INSU_SM/',checkFileName];
%             load(fullPath); % DataSet
%             
%             if k == 1
%                 name_stn = VAR.Station{1, 1};
%                 
%             end
%             
%             lat_stn_all = [lat_stn_all;VAR.Station{1, 2}];
%             lon_stn_all = [lon_stn_all;VAR.Station{1, 3}];
%             ele_stn_all = [ele_stn_all;VAR.Station{1, 4}];
%             dth_stn_all = [dth_stn_all;VAR.Station{1, 5}];
%             
%             sm_insitu_stn_all = [sm_insitu_stn_all,VAR.SOILM];
%             lst_insitu_stn_all = [lst_insitu_stn_all,VAR.TS+ 273.15];
%             
%         end
%         lat_stn = nanmean(lat_stn_all);
%         lon_stn = nanmean(lon_stn_all);
%         ele_stn = nanmean(ele_stn_all);
%         dth_stn = nanmean(dth_stn_all);
%         
%         [any_nan_rows, ~] = find(isnan(sm_insitu_stn_all));
%         sm_insitu_stn_all(any_nan_rows,:) = NaN;
%         sm_insitu_stn = nanmean(sm_insitu_stn_all,2);
%         
%         [any_nan_rows, ~] = find(isnan(lst_insitu_stn_all));
%         lst_insitu_stn_all(any_nan_rows,:) = NaN;
%         lst_insitu_stn = nanmean(lst_insitu_stn_all,2);
%         % ====================================
%         
%         checkFileName = [name_stn,'.mat'];
%         fullPath = ['INSU_SM/',checkFileName];
%         load(fullPath); % VAR
%         
%         ROW_no = ceil((b - lat_stn)/cellSizeCoarse);
%         row_no  = ceil((b - lat_stn)/cellSizeTobe);
%         row_no_local = row_no - (ROW_no-1)*noCells;
%         
%         COL_no = ceil((lon_stn - c)/cellSizeCoarse);
%         col_no = ceil((lon_stn - c)/cellSizeTobe);
%         col_no_local = col_no - (COL_no-1)*noCells;
%         
%         vi_fine_stn = vi_fine(row_no_local,col_no_local,:); vi_fine_stn = vi_fine_stn(:);
%         sm_fine_stn = sm_fine(row_no_local,col_no_local,:); sm_fine_stn = sm_fine_stn(:);
%         maxSM_stn2 = maxSM_all(row_no,col_no);
%         
%         if isnan(maxFit) ~= 1 && tc_stn < 10 && wf_stn < 10
%             
%             tempDataset = [data_datenum,sm_insitu_stn,sm_coarse_stn,sm_fine_stn,...
%                 lst_insitu_stn, vi_fine_stn];
%             tempDataset_ori = tempDataset;
%             [any_nan_rows, ~] = find(isnan(tempDataset(:,2:4)));
%             tempDataset(any_nan_rows,2:4) = NaN;
%             
%             nr_nonnan = sum(~isnan(tempDataset(:,2)));
%             
%             % Station information
%             formatSpec = '%s';
%             Networks = textscan(name_stn, formatSpec,...
%                 'Delimiter', '_');
%             Networks = Networks{1, 1}{1, 1};
%             Networks_all = [Networks_all;Networks];
%             
%             sm_fine_all = sm_fine;
%             
%             try
%                 clay_stn = VAR.SOIL(1,2);
%                 sand_stn = VAR.SOIL(3,2);
%                 silt_stn = 100-(clay_stn+sand_stn);
%                 
%                 [SC_stn, ~, SCINT_stn] = soil_classification(sand_stn/100, clay_stn/100, 'usda',0);
%                 
%                 maxSM_stn1 = VAR.SOIL(4,2);
%                 
%             catch
%                 clay_stn = NaN;
%                 sand_stn = NaN;
%                 silt_stn = NaN;
%                 SC_stn = NaN;
%                 SCINT_stn = NaN;
%                 
%                 maxSM_stn1 = NaN;
%                 
%             end
%             
%             stn_inform = {ROW_no,COL_no,...
%                 name_stn, lat_stn,lon_stn,ele_stn,dth_stn};
%             
%             temp_sm_insitu = tempDataset(:,2); % 2: In-situ
%             temp_sm_coarse = tempDataset(:,3); % 3: Coarse SM
%             temp_sm_fine = tempDataset(:,4); % 4: Fine SM
%             temp_lst_insitu = tempDataset(:,5); % 5: In-situ lst
%             mean_lst_insitu  = nanmean(temp_lst_insitu);
%             temp_vi_stn = tempDataset(:,6); % 6: Fine VI
%             mean_vi_fine  = nanmean(temp_vi_stn);
%             
%             % Correlation coefficients
%             [corr_coarse_ori,~] = corrcoef(tempDataset_ori(:,2), tempDataset_ori(:,3),'rows','pairwise');
%             corr_coarse_ori = corr_coarse_ori(2,1);
%             
%             [corr_coarse,~] = corrcoef(temp_sm_insitu, temp_sm_coarse,'rows','pairwise');
%             corr_coarse = corr_coarse(2,1);
%             [corr_fine,~] = corrcoef(temp_sm_insitu, temp_sm_fine,'rows','pairwise');
%             corr_fine = corr_fine(2,1);
%             
%             % RMSE
%             RMSE_coarse = sqrt(nanmean((temp_sm_insitu - temp_sm_coarse).^2));
%             RMSE_fine = sqrt(nanmean((temp_sm_insitu - temp_sm_fine).^2));
%             
%             % Bias
%             bias_coarse = nanmean(temp_sm_insitu) - nanmean(temp_sm_coarse);
%             bias_fine = nanmean(temp_sm_insitu) - nanmean(temp_sm_fine);
%             
%             % unbiased RMSE
%             ubRMSE_coarse = sqrt(RMSE_coarse^2 - (bias_coarse)^2);
%             ubRMSE_fine = sqrt(RMSE_fine^2 - (bias_fine)^2);
%             
%             % Slope of linear regression
%             S_coarse = corr_coarse*nanstd(temp_sm_coarse)/nanstd(temp_sm_insitu);
%             S_fine = corr_fine*nanstd(temp_sm_fine)/nanstd(temp_sm_insitu);
%             
%             % G_down (Merlin et al. (2015))
%             G_effi  = (abs(1-S_coarse) - abs(1-S_fine))/(abs(1-S_coarse) + abs(1-S_fine));
%             G_prec  = (abs(1-corr_coarse) - abs(1-corr_fine))/(abs(1-corr_coarse) + abs(1-corr_fine));
%             G_accu = (abs(bias_coarse) - abs(bias_fine))/(abs(bias_coarse) + abs(bias_fine));
%             
%             G_down = (G_effi + G_prec + G_accu)/3;
%             
%             % Data temporal coverage (%)
%             sm_coarse_ori = tempDataset_ori(:,3); % 3: Coarse SM
%             sm_fine_ori = tempDataset_ori(:,4); % 4: Fine SM
%             data_percent = sum(~isnan(sm_fine_ori ))/sum(~isnan(sm_coarse_ori ))*100;
%             
%             temp = [stn_inform,... % 1 to 7
%                 nr_nonnan,... % 8
%                 corr_coarse, corr_fine,... % 9 to 10
%                 RMSE_coarse, RMSE_fine,... % 11 to 12
%                 bias_coarse, bias_fine,...% 13 to 14
%                 ubRMSE_coarse, ubRMSE_fine,... % 15 to 16
%                 mean_lst_insitu, mean_vi_fine, opt_k,maxFit,row_no,col_no,[tc_stn,wf_stn],... % 17 to 23
%                 tempDataset_ori,...% 24
%                 nanstd(sm_coarse_ori),nanstd(sm_fine_ori),sm_fine_all,... % 25,26,27
%                 data_percent,opt_decay,clay_stn,sand_stn,silt_stn,SC_stn,SCINT_stn,G_down,maxSM_stn1,maxSM_stn2,LP_coarse];
%             % 28                29            30         31          32        33        34             35          36                37
%             
%             if nr_nonnan >= minObs && corr_coarse_ori > 0
%                 Dataset_all = [Dataset_all;temp];
%                 
%             end
%             
%         end        
%     end    
% end
% 
% Dataset_all = sortrows(Dataset_all,1);
% 
% % station_coord_coa = cell2mat(Dataset_all(:,1:2));
% % station_coord_coa_combined = unique(station_coord_coa,'rows');
% 
% save_filename = ['Results_',RES,'.mat'];
% save(save_filename,'Dataset_all','-v7.3');% to be edited