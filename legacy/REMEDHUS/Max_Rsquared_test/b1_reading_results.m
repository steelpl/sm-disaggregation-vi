% Scriped by : Seokhyeon Kim
% Date : 25-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

minObs = 100;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
CNT = [];%'_USA'; % '_CONST', '_USA', or []
TYP = 'ORI'; % 'ORI', 'GNE', 'GBI', 'BOX', 'TEST', 'JFL'

load(['THETA_S_',RES,'.mat']) % 'maxSM_all': Saturation moisture

load('IN_SITU_STN_INFORMATION.mat')

if strcmp(CNT,'_CONST') == 1
    load(['Results_REMEDHUS_',RES,'.mat']) % Dataset_all
    para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
    para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));
    %     para_all.maxFit: to be calculated
    para_all.L = nanmean(cell2mat(Dataset_all(:,22)));
    para_all.I = nanmean(cell2mat(Dataset_all(:,36)));
    
elseif strcmp(CNT,'_USA') == 1
    load(['Results_', RES,'.mat'])
    para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
    para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));
    %     para_all.maxFit: to be calculated
    para_all.L = nanmean(cell2mat(Dataset_all(:,22)));
    para_all.I = nanmean(cell2mat(Dataset_all(:,36)));
    
else % using optimal parameters
    load('opt_decay_all.mat'); load('opt_k_all.mat');
    load('LP_coarse_all.mat'); load('maxFit_all.mat')
    load('I_all.mat')
    
end

cellSizeCoarse = 0.25; % in degree    
if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree    
    station_indices = cell2mat(station_inform_all(:,9:10));
        
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree    
    station_indices = cell2mat(station_inform_all(:,11:12));    
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);
station_indices = unique(station_indices,'rows');

a = 41.00; b = 41.75; % Latitude limits
c = -5.75; d = -5.00; % Longitude limits

ROW_start = (90-b)/0.25+1; ROW_end = (90-a)/0.25;
COL_start = (180+c)/0.25+1; COL_end = (180+d)/0.25;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(ROW_start:ROW_end, COL_start:COL_end);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(ROW_start:ROW_end, COL_start:COL_end);

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

load('OBSTIME_COA_daily.mat')
data_datenum =[];
for i = 1:size(date_list_selected,1)    
    tempObstime = obstime_crop(:,:,i);
    tempObstime = nanmean(tempObstime(:));
    data_datenum =[data_datenum;tempObstime];
    
end

nanx = isnan(data_datenum);
t    = 1:numel(data_datenum);
data_datenum(nanx) = interp1(t(~nanx), data_datenum(~nanx), t(nanx));

data_datenum(1:startDate_pro_idx-1,:) = [];

if isnan(data_datenum(end,1)) == 1
    data_datenum(end,1) = data_datenum(end-1,1) + 1;
    
end

fullPath = 'NDVI_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
vi_coarse_raw = vi_coarse;
vi_coarse(:,:,1:startDate_pro_idx-1) = [];

fullPath = ['NDVI_',RES,'_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);
vi_fine(:,:,1:startDate_pro_idx-1) = [];

fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
sm_coarse_raw = sm_coarse;
sm_coarse(:,:,1:startDate_pro_idx-1) = [];

fullPath = ['SM_',RES,'_daily_',TYP,CNT,'.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = 'P_CHIRPS_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['rain_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

Dataset_all ={};
Networks_all = {};
for i = 1:size(station_indices,1)
    
    stn_ind = find(station_indices(i,1) == station_indices (:,1) &...
        station_indices(i,2) == station_indices (:,2));
    
    lat_stn_all = [];
    lon_stn_all = [];
    ele_stn_all = [];
    dth_stn_all = [];
    
    sm_insitu_stn_all = [];
    lst_insitu_stn_all = [];
    
    for j = 1:size(stn_ind,1)
        
        checkFileName = [station_inform_all{stn_ind(j,1), 2},'.mat'];
        fullPath = ['INSU_SM/',checkFileName];
        load(fullPath); % DataSet
        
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
        
    ROW = ceil((b - lat_stn)/cellSizeCoarse);
    row  = ceil((b - lat_stn)/cellSizeTobe);
        
    COL = ceil((lon_stn - c)/cellSizeCoarse);
    col = ceil((lon_stn - c)/cellSizeTobe);
    
%     Ele_stn = NaN;
%     Ele_stn = DEM(row_no,col_no);
    tc_stn = tc(ROW,COL);
    wf_stn = wf(ROW,COL);
    
    vi_fine_stn = vi_fine(row,col,:); vi_fine_stn = vi_fine_stn(:);
    vi_coarse_stn = vi_coarse(ROW,COL,:); vi_coarse_stn = vi_coarse_stn(:);
    sm_coarse_stn = sm_coarse(ROW,COL,:); sm_coarse_stn = sm_coarse_stn(:);    
    sm_fine_stn = sm_fine(row,col,:); sm_fine_stn = sm_fine_stn(:);    
    maxSM_stn1 = maxSM_all(row,col);
    
    rain_coarse_stn = rain_coarse(ROW,COL,:); rain_coarse_stn = rain_coarse_stn(:);
    
    if isempty(CNT) == 1
        opt_decay = opt_decay_all(ROW,COL);
        opt_k = opt_k_all(ROW,COL);
        LP_coarse = LP_coarse_all(ROW,COL);        
        maxFit = maxFit_all(ROW,COL);
        I = I_all(ROW,COL);
        
    else
        opt_decay = para_all.alpha;
        opt_k = para_all.wsize;
        LP_coarse = para_all.L;        
        I = para_all.I;        
        
        sm_coarse_raw_stn = sm_coarse_raw(ROW,COL,:); sm_coarse_raw_stn = sm_coarse_raw_stn(:);
        vi_coarse_raw_stn = vi_coarse_raw(ROW,COL,:); vi_coarse_raw_stn = vi_coarse_raw_stn(:);
        
        avgsm = fun_waSM(sm_coarse_raw_stn,opt_decay,opt_k);
%         avgsm(1:startDate_pro_idx-1,:) = [];
%         avgsm(isnan(sm_coarse_stn)) = NaN;
        
        avgsm_hat = LP_coarse*vi_coarse_raw_stn + I;
        
        SST = (avgsm - nanmean(avgsm));
        SST = nansum(SST.*SST);
        
        SSR = (avgsm - avgsm_hat);
        SSR = nansum(SSR.*SSR);
        
        maxFit = 1 - SSR/SST;
        
    end    
    
    
    if isnan(maxFit) ~= 1 && tc_stn < 10 && wf_stn < 10
                 
        tempDataset = [data_datenum,sm_insitu_stn,sm_coarse_stn,sm_fine_stn,...
            lst_insitu_stn, vi_fine_stn,rain_coarse_stn];
        tempDataset_ori = tempDataset;
        [any_nan_rows, ~] = find(isnan(tempDataset));
        tempDataset(any_nan_rows,2:end) = NaN;
        
        nr_nonnan = sum(~isnan(tempDataset(:,2)));
        
        % Station information        
        formatSpec = '%s';
        Networks = textscan(name_stn, formatSpec,...
            'Delimiter', '_');
        Networks = Networks{1, 1}{1, 1};
        Networks_all = [Networks_all;Networks];        
                
        row_start = (ROW-1)*noCells + 1; row_end = ROW*noCells;
        col_start = (COL-1)*noCells + 1; col_end = COL*noCells;
        sm_fine_all = sm_fine(row_start:row_end, col_start:col_end,:);
                
        try
            clay_stn = VAR.SOIL(1,2);
            sand_stn = VAR.SOIL(3,2);
            silt_stn = 100-(clay_stn+sand_stn);
            
            [SC_stn, ~, SCINT_stn] = soil_classification(sand_stn/100, clay_stn/100, 'usda',0);
            
            maxSM_stn2 = VAR.SOIL(4,2);
            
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
        temp_vi_stn = tempDataset(:,6); % 6: Coarse VI
        mean_vi_coarse  = nanmean(temp_vi_stn);
        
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
        bias_coarse = nanmean(temp_sm_insitu) - nanmean(temp_sm_coarse);
        bias_fine = nanmean(temp_sm_insitu) - nanmean(temp_sm_fine);
        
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
        sm_fine_ori = tempDataset_ori(:,4); % 4: Fine SM
        data_percent = sum(~isnan(sm_fine_ori ))/sum(~isnan(sm_coarse_ori ))*100;
        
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
            tempDataset_ori,sm_fine_all,I]; % 34 to 36
        
        if nr_nonnan >= minObs && corr_coarse_ori >0
            Dataset_all = [Dataset_all;temp];
            
        end
        
    end
    
    
end

Dataset_all = sortrows(Dataset_all,1);

save_filename = ['Results_REMEDHUS_',RES,CNT,'.mat'];
save(save_filename,'Dataset_all','-v7.3');% to be edited