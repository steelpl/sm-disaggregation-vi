% Scriped by : Seokhyeon Kim
% Date : 17-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';
minObs = 100; % minimum number of observations to calculate correlation coefficients
maxWsize = 100;

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% (3) VTCI
VTYP = []; % '_GRID', '_ALL', '_CC', '_INT', [];

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

fullPath = [SM, '_raw_fill.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_rs = ',var_name,';']); eval(['clear ',var_name,';']);

if isempty(VTYP) ~= 1
    fullPath = ['VTCI_',VI,VTYP,'_COA','.mat'];
    
else 
    fullPath = [VI,'_COA_smoothn_daily','.mat'];
    
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

R_all = single(NaN*ones(101,233,maxWsize));
for window_size = 1:maxWsize
    tic
    for row = 1:101
        for col = 1:233
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10
            
                rawData = sm_rs(row,col,:);rawData = rawData(:);
                avgData = nanmoving_average(rawData,window_size,1);
                avgData = avgData(startInd_pro:endInd_pro,1);
                viData = vi(row,col,startInd_pro:endInd_pro);viData=viData(:);
                
                %                 noObs = sum(~isnan(avgData));
                %                 if noObs >= minObs
                [R,P] = corrcoef(avgData,viData,'rows','pairwise');
                if P(2,1) <= 0.05
                    R_all(row,col,window_size) = R(2,1);                
                end                
            end
        end
    end
    toc
end

if isempty(VTYP) ~= 1
    save_filename = [outputFolder,'\R_',SM,'_',VI,'_VTCI',VTYP,'.mat'];
    
else
    save_filename = [outputFolder,'\R_',SM,'_',VI,'.mat'];

end
save(save_filename,'R_all','-v7.3');
