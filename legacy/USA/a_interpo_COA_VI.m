% Scriped by : Seokhyeon Kim
% Date : 17-05-2016
% Matlab version : R2016a
% Objectives : Linearly interpolating 16-day VI to daily time step

clear; close all; clc;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);

nanMaps = single(ones(101,233));
nanMaps(coastline_map == 0) = NaN;
nanMaps = repmat(nanMaps,[1,1,80]);

load('dateNumSM.mat')
load('dateNumVI.mat')

load('EVI_COA.mat') % EVI
load('NDVI_COA.mat') % NDVI

EVI_smoothn = smoothn(EVI,10^-6, 'robust');
NDVI_smoothn = smoothn(NDVI,10^-6, 'robust');

EVI_smoothn(isnan(nanMaps)) = NaN;
NDVI_smoothn(isnan(nanMaps)) = NaN;

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start date of timeseries
startDate = 20120801; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20151231; % Input End Date
endInd = find(endDate == date_list(:,1));

x = dateNumsVI;
xq = dateNumsSM;

evi = single(NaN*ones(101,233,size(xq,1)));
ndvi = single(NaN*ones(101,233,size(xq,1)));
for row  = 1:101
    tic
    disp(num2str(row));
    for col = 1:233
        % EVI
        v = EVI_smoothn(row, col,:); v = v(:);        
        evi(row, col,:) = interp1(x,v,xq);
        
        % NDVI
        v = NDVI_smoothn(row, col,:); v = v(:);        
        ndvi(row, col,:) = interp1(x,v,xq);        
    end
    toc
end

saveFileName = 'EVI_COA_smoothn_daily.mat';
save(saveFileName,'evi','-v7.3');

saveFileName = 'NDVI_COA_smoothn_daily.mat';
save(saveFileName,'ndvi','-v7.3');

% clear; close all; clc;
% 
% load('dateNumSM.mat')
% load('dateNumVI.mat')
% 
% load('EVI_COA.mat')
% load('NDVI_COA.mat')
% 
% x = dateNumsVI; xq = dateNumsSM;
% 
% evi = single(NaN*ones(101,233,1248));
% ndvi = single(NaN*ones(101,233,1248));
% for row  = 1:101
%     tic
%     disp(num2str(row));
%     for col = 1:233
%         % EVI
%         v = EVI(row, col,:); v = v(:);        
%         evi(row, col,:) = interp1(x,v,xq);
%         
%         % NDVI
%         v = NDVI(row, col,:); v = v(:);        
%         ndvi(row, col,:) = interp1(x,v,xq);        
%     end
%     toc
% end
% 
% saveFileName = 'EVI_COA_daily.mat';
% save(saveFileName,'evi','-v7.3');
% 
% saveFileName = 'NDVI_COA_daily.mat';
% save(saveFileName,'ndvi','-v7.3');