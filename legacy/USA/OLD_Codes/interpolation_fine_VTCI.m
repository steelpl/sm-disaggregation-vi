% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : to apply disaggregation method over grids where any in-situ
% station exists

clear; close all; clc;

no_workers = 12; % Number of workers for implementing 'parfor' - 20 workers are maximum

% MODIS VI to be interploated
VI = 'NDVI'; % 'NDVI' or 'EVI'

load('ERA_st.mat'); 
load(['VmaxTminT_',VI,'.mat']); % VT = [vi, minLST, maxLST]

inputFolder=[VI,'_fine_daily']; % output folder

outputFolder=[VI,'_VTCI_fine_daily']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

fullList = dir(inputFolder);
no_cases = length(fullList);
non_completed_fileList = {};
for i=3:no_cases    
    if  ismember(fullList(i).name,completed_fileList) == 0
        non_completed_fileList =...
            [non_completed_fileList; cellstr(fullList(i).name)];
    end
end

parpool('local',no_workers);
no_cases = length(non_completed_fileList);
parfor ii = 1:no_cases
    fun_interpolation_fine_VTCI(ii, non_completed_fileList, ERA_st,VT,...
        inputFolder,outputFolder)
    
end




clear; close all; clc;

no_workers = 12; % Number of workers for implementing 'parfor' - 20 workers are maximum

% MODIS VI to be interploated
VI = 'EVI'; % 'NDVI' or 'EVI'

load('ERA_st.mat'); 
load(['VmaxTminT_',VI,'.mat']); % VT = [vi, minLST, maxLST]

inputFolder=[VI,'_fine_daily']; % output folder

outputFolder=[VI,'_VTCI_fine_daily']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

fullList = dir(inputFolder);
no_cases = length(fullList);
non_completed_fileList = {};
for i=3:no_cases    
    if  ismember(fullList(i).name,completed_fileList) == 0
        non_completed_fileList =...
            [non_completed_fileList; cellstr(fullList(i).name)];
    end
end

% parpool('local',no_workers);
no_cases = length(non_completed_fileList);
parfor ii = 1:no_cases
    fun_interpolation_fine_VTCI(ii, non_completed_fileList, ERA_st,VT,...
        inputFolder,outputFolder)
    
end