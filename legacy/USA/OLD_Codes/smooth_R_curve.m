% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'EVI'; % 'NDVI' or 'EVI'

% Loading datasets
load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);

load([outputFolder,'/','R_',SM,'_',VI,'.mat']);
[maxR, kavg] = max(R_all, [], 3); kavg(isnan(maxR) == 1) = NaN;
kavg = round(nanmean(kavg(:)));

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

R_smooth = single(NaN*ones(size(R_all)));
K = single(NaN*ones(101,233));
for row = 1:101
    tic
    for col = 1:233
        tempR = R_all(row, col, :); tempR = tempR(:);
        no_non_nans = ~isnan(tempR); no_non_nans = sum(no_non_nans);
        if coastIdx(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                no_non_nans ~= 0
            
            smoothR = smooth(tempR,0.2,'rloess');
            R_smooth(row,col,:) = smoothR;
            
            [ps, vs] = findinflections(0, smoothR); k = min([ps;vs]);
            if isempty(k) ~= 1 
                K(row,col) = k; 
            else
                K(row,col) = 9999; 
            end
            
        end
    end % loop over col
    toc
end % loop row

tempKmean = K(:); tempKmean(tempKmean == 9999) = NaN;
tempKmean = nanmean(tempKmean);

K(K == 9999) = round(tempKmean);
    
save_filename = [outputFolder,'\R_',SM,'_',VI,'_smooth.mat'];
save(save_filename,'R_smooth','-v7.3');

save_filename = [outputFolder,'\K_',SM,'_',VI,'_smooth.mat'];
save(save_filename,'K','-v7.3');