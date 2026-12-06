% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% VTCI
VTCI = []; % '_VTCI', '_VTCI_CC', [];

% k type
KTYP = '_absmax';

% Loading datasets
load('coastline_map.mat'); coastIdx = coastline_map(457:512,1273:1332);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(457:512,1273:1332);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(457:512,1273:1332);

fullPath = [outputFolder,'\K_',SM,'_',VI,KTYP,'.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['k = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = [SM,'_raw.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = [VI,'_COA_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

LP = single(NaN*ones(56,60,endInd_pro-startInd_pro+1));
for dateIdx = startInd_pro:endInd_pro
    tic
    for row = 1:56
        for col = 1:60
            if coastIdx(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                    isnan(k(row, col)) ~= 1 && tc(row, col) < 10 && wf(row, col) < 10
                
                sm = sm_coarse(row, col, dateIdx-k(row, col)+1:dateIdx); sm = sm(:);
                tempVI = vi(row, col,:); tempVI = tempVI(:);
                
                LP(row,col,dateIdx) = nanmean(sm)/tempVI(dateIdx,1);
                
            end
        end % loop over col
    end % loop row
    toc
end % loop over days

LP(:,:,1:startInd_pro-1) = [];

save_filename = [outputFolder,'\LP_',SM,'_',VI,KTYP,'.mat'];
save(save_filename,'LP','-v7.3');