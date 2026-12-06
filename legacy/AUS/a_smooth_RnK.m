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

load([outputFolder,'/','R_',SM,'_',VI,'.mat']);

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

R_smooth = single(NaN*ones(size(R_all)));
K = single(NaN*ones(56,60));
for row = 1:56
    tic
    for col = 1:60
        tempR = R_all(row, col, :); tempR = tempR(:);
        no_non_nans = ~isnan(tempR); no_non_nans = sum(no_non_nans);
        if coastIdx(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                no_non_nans ~= 0 && tc(row, col) < 10 && wf(row, col) < 10
            
            smoothR = smooth(tempR,0.2,'rloess');         
            R_smooth(row,col,:) = smoothR;
            
            [ps, vs] = findinflections(0, smoothR); 
            temppvs = [[ps;vs],[abs(smoothR(ps));abs(smoothR(vs))]];
            [~,maxIdx] = max(temppvs(:,2));
                        
            if isempty(maxIdx) ~= 1 
                K(row,col) = temppvs(maxIdx,1); 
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

save_filename = [outputFolder,'\R_',SM,'_',VI,VTCI,'_smooth.mat'];
save(save_filename,'R_smooth','-v7.3');

save_filename = [outputFolder,'\K_',SM,'_',VI,VTCI,KTYP,'.mat'];
save(save_filename,'K','-v7.3');