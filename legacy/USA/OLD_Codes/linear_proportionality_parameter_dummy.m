% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';

% (1) RS soil moisture
SM = 'JAXA'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% Loading datasets
load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);

load([outputFolder,'/','R_',SM,'_',VI,'_dummy.mat']);
[maxR,k] = max(R_all,[],3);
k(coastIdx~=1 | isnan(maxR)==1) = NaN;

load([SM,'_raw.mat']);
var_name = whos('-file',[SM,'_raw.mat']);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

load([VI,'_coarse_daily_',SM,'.mat']);
var_name = whos('-file',[VI,'_coarse_daily_',SM,'.mat']);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

LP = single(NaN*ones(101,233));
for dateIdx = startInd_pro:endInd_pro
    tic
    for row = 1:101
        for col = 1:233
            if coastIdx(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                    isnan(maxRabs(row, col)) ~= 1
                sm = sm_coarse(row, col, dateIdx-k(row, col)+1:dateIdx); sm = sm(:);
                tempVI = vi(row, col,dateIdx);                
%                 LP(row,col) = nansum(sm)/tempVI;
                 LP(row,col) = nanmean(sm)/tempVI;
            end
        end % loop over col
    end % loop row
    toc
end % loop over days

save_filename = [outputFolder,'\LP_',SM,'_',VI,'.mat'];
save(save_filename,'LP','-v7.3');

save_filename = [outputFolder,'\LP_',SM,'_',VI,'.mat'];
save(save_filename,'LP','-v7.3');

 testMap = R_all(:,:,27);
 figure;imagesc(testMap)
 test = R_all(10,100,:); test = test(:);
 figure;plot(test);

 testSM = sm_coarse(12,5,:); testSM = testSM(:);
 figure;plot(testSM);