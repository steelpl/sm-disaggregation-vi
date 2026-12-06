% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : to apply disaggregation method over grids where any in-situ
% station exists

clear; close all; clc;

no_workers = 15; % Number of workers for implementing 'parfor' - 20 workers are maximum

% MODIS VI to be interploated
VI = 'NDVI'; % 'NDVI' or 'EVI'

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);
[CC, ~] = geotiffread('wcs_25.tiff'); CC = double(CC(163:263,221:453));
CC(CC == 0) = NaN;

A = 1:3; % 1 : tropical
B = 4:7; % 2 : arid
C = 8:16; % 3 : temperate
D = 17:32; % 4 : cold & 5: polar
% D = 17:28; % 4 : cold
% E = 29:30;% 5 : polar

CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
% CC(ismember(CC, E)) = 105;

CC = CC - 100; CC(CC < 0) = NaN; 
CC_fill = round(smoothn(CC)); CC_fill(coastIdx ~= 1) =NaN;

load('ERA_st.mat'); 

inputFolder=[VI,'_medium_daily']; % output folder

outputFolder=[VI,'_VTCI_CC_medium_daily']; % output folder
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
    fun_interpolation_medium_VTCI_CC(ii, non_completed_fileList, ERA_st,CC_fill,VI,...
        inputFolder,outputFolder)
    
end



clear; close all; clc;

no_workers = 15; % Number of workers for implementing 'parfor' - 20 workers are maximum

% MODIS VI to be interploated
VI = 'EVI'; % 'NDVI' or 'EVI'

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);
[CC, ~] = geotiffread('wcs_25.tiff'); CC = double(CC(163:263,221:453));
CC(CC == 0) = NaN;

A = 1:3; % 1 : tropical
B = 4:7; % 2 : arid
C = 8:16; % 3 : temperate
D = 17:32; % 4 : cold & 5: polar
% D = 17:28; % 4 : cold
% E = 29:30;% 5 : polar

CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
% CC(ismember(CC, E)) = 105;

CC = CC - 100; CC(CC < 0) = NaN; 
CC_fill = round(smoothn(CC)); CC_fill(coastIdx ~= 1) =NaN;

load('ERA_st.mat'); 

inputFolder=[VI,'_medium_daily']; % output folder

outputFolder=[VI,'_VTCI_CC_medium_daily']; % output folder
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
    fun_interpolation_medium_VTCI_CC(ii, non_completed_fileList, ERA_st,CC_fill,VI,...
        inputFolder,outputFolder)
    
end

