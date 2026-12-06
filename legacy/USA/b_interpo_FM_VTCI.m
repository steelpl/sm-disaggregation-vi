% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : to apply disaggregation method over grids where any in-situ
% station exists

clear; close all; clc;

no_workers = 15; % Number of workers for implementing 'parfor'

% Spatial resolution
RES = 'MED'; % 'FINE' (250 m) or 'MED' (1 km)

% MODIS VI to be interploated
VI = 'NDVI'; % 'NDVI' or 'EVI'

% VTCI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', '_INT', []

% SM Type
STYP = []; % '_fill';

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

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

CC = CC - 100; CC(CC < 0) = NaN; CC_vector = CC(:);
CC_fill = round(smoothn(CC)); 

% if strcmp(STYP,'_fill') == 1
    fullPath = 'ERA_st_fill.mat';
% else
%     fullPath = 'ERA_st.mat';
% end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);

inputFolder=[VI,'_',RES,'_daily']; % output folder

outputFolder=[VI,'_VTCI',VTYP,'_',RES,'_daily',STYP]; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

fullList = dir(inputFolder);
no_cases = length(fullList);
non_completed = {};
for i=3:no_cases    
    if  ismember(fullList(i).name,completed_fileList) == 0
        non_completed =...
            [non_completed; cellstr(fullList(i).name)];
    end
end

parpool('local',no_workers);
no_cases = length(non_completed);
parfor i = 1:no_cases
    
    fun_interpo_FM_VTCI(i, non_completed,...
        lst_all,RES,VI,VTYP,STYP,CC_fill,...
        inputFolder,outputFolder)
    
end