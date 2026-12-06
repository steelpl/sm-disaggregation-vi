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
VI = 'EVI'; % 'NDVI' or 'EVI'

% Loading datasets
load([SM,'_raw.mat']);
var_name = whos('-file',[SM,'_raw.mat']);
var_name = var_name.name;
eval(['sm_rs = ',var_name,';']);
eval(['clear ',var_name,';']);

load([VI,'_coarse_daily.mat']);
var_name = whos('-file',[VI,'_coarse_daily.mat']);
var_name = var_name.name;
eval(['vi = ',var_name,';']);
eval(['clear ',var_name,';']);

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
                rawData = sm_rs(row,col,:);rawData = rawData(:);
                avgData = nanmoving_average(rawData,window_size,1);
                avgData = avgData(startInd_pro:endInd_pro,1);
                viData = vi(row,col,startInd_pro:endInd_pro);viData=viData(:);
                
                noObs = ~isnan(avgData); noObs = sum(noObs);                
                if noObs >= minObs                    
                    [R,p] = corrcoef(avgData,viData,'rows','pairwise');
                    R_all(row,col,window_size) = R(2,1);                    
                end                
            end
        end
    end
    toc
end

save_filename = [outputFolder,'\R_',SM,'_',VI,'.mat'];
save(save_filename,'R_all','-v7.3');

% [maxRreal,maxIdxreal] = max(R_all,[],3);
% maxIdxreal(coastIdx~=1 | isnan(maxRreal)==1) = NaN;
% 
% Rabs = abs(R_all);
% [maxRabs,maxIdxabs] = max(Rabs,[],3);
% maxIdxabs(coastIdx~=1 | isnan(maxRabs)==1) = NaN;
% 
% vi_dummy = single(NaN*ones(size(vi)));
% for row = 1:101
%     tic
%     for col = 1:233
%         if coastIdx(row, col) == 1 % 0: water, 1: in-land, 2: waterside
%             tempvi = vi(row, col, :); tempvi = tempvi(:);
%             if maxRreal(row, col) ~= maxRabs(row, col) % In case of Negative correlation
%                 tempvi = 1 - tempvi; % to make positive correaltion
%                 vi_dummy(row, col, :) = tempvi;                
%             end            
%         end
%     end
%     toc
% end
% 
% save_filename = [VI,'_coarse_daily_',SM,'.mat'];
% save(save_filename,'vi_dummy','-v7.3');