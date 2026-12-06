% Scriped by : Seokhyeon Kim
% Date : 17-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';
minObs = 100; % minimum number of observations to calculate correlation coefficients
maxWsize = 150;

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% Loading datasets
load([SM,'_raw.mat']);
var_name = whos('-file',[SM,'_raw.mat']);
var_name = var_name.name;
eval(['sm_rs = ',var_name,';']);
eval(['clear ',var_name,';']);

load(['VTCI_',VI,'_CC.mat']);
var_name = whos('-file',['VTCI_',VI,'_CC.mat']);
var_name = var_name.name;
eval(['vtci = ',var_name,';']);

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);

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
            if coastIdx(row, col) == 1 % 0: water, 1: in-land, 2: waterside
%                 rowStart = row-1; if rowStart < 1; rowStart = row; end
%                 rowEnd = row+1; if rowEnd > 101; rowEnd = 101; end
%                 colStart = col-1; if colStart < 1; colStart = row; end
%                 colEnd = col+1; if colEnd > 233; colEnd = 233; end
                    
                rawData = sm_rs(row,col,:); rawData = rawData(:);
                avgData = nanmoving_average(rawData,window_size,1);
                avgData = avgData(startInd_pro:endInd_pro,1);
                vtciData = vtci(row,col,startInd_pro:endInd_pro);vtciData=vtciData(:);
                
                noObs = ~isnan(avgData); noObs = sum(noObs);                
                if noObs >= minObs                    
                    [R,~] = corrcoef(avgData,vtciData,'rows','pairwise');
                    R_all(row,col,window_size) = R(2,1);                    
                end                
            end
        end
    end
    toc
end

save_filename = [outputFolder,'\R_',SM,'_',VI,'_VTCI_CC.mat'];
save(save_filename,'R_all','-v7.3');

% maxMap = max(R_all, [], 3);
% 
% R = 21; C = 14;
% test = R_all(R, C, :); test = test(:); test = smooth(test,0.1,'rloess');           
% plot(test)
