% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare parameters for SM disaggregation

clear; close all; clc;

no_workers = 20; % Number of workers for implementing 'parfor' - 20 workers are maximum

VI = 'NDVI'; % Vagetation index to handle

load('IN_SITU_STN_INFORMATION.mat')
station_coord = cell2mat(inform_stn_all(:,7:8));
station_coord_combined = unique(station_coord,'rows');

fullPath = 'SM_COA_daily.mat'; % Loading coarse SM
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

inputVI = [VI,'_COA'];

outputFolder=[VI,'_PARA']; % output folder
mkdir(outputFolder) % make the output folder

% date_list = FUN_GenDateList(2009, 2011);
% startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
% endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries

non_completed = [];
for cellIdx = 1:size(station_coord_combined,1)
    
    Row = station_coord_combined(cellIdx,1); 
    Col = station_coord_combined(cellIdx,2);
    
    tempName = ['ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
    filePath = [outputFolder,'/',tempName];
    file_exist_output = exist(filePath, 'file'); 
    
    if file_exist_output ~= 2        
        non_completed = [non_completed; Row,Col];
        
    end
    
end

% parpool('local',no_workers);
for stnIdx = 1:size(non_completed,1)
    
    fun_prepare_Parameters_SIMPLE(stnIdx, non_completed,inform_stn_all,...
        sm_coarse,inputVI,outputFolder)
    
end