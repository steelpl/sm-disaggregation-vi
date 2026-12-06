% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : to apply disaggregation method over grids where any in-situ
% station exists

clear; close all; clc;

no_workers = 15; % Number of workers for implementing 'parfor' - 20 workers are maximum

% MODIS VI to be interploated
VI = 'NDVI'; % 'NDVI' or 'EVI'

load('StationsDetails_Global_med.mat'); % station_list_details
load('StationsInGrids_Global_med.mat'); % station_indices

outputFolder=[VI,'_medium_daily']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

date_list = FUN_GenDateList(2010, 2020);

no_cases = length(station_indices);
% parpool('local',no_workers);
parfor i=1:no_cases    
    fun_interpolation_medium_VI(VI,station_indices{i,:},station_list_details,date_list,outputFolder)    
end



clear; close all; clc;

no_workers = 12; % Number of workers for implementing 'parfor' - 20 workers are maximum

% MODIS VI to be interploated
VI = 'EVI'; % 'NDVI' or 'EVI'

load('StationsDetails_Global_med.mat'); % station_list_details
load('StationsInGrids_Global_med.mat'); % station_indices

outputFolder=[VI,'_medium_daily']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

date_list = FUN_GenDateList(2010, 2020);

no_cases = length(station_indices);
% parpool('local',no_workers);
parfor i=1:no_cases    
    fun_interpolation_medium_VI(VI,station_indices{i,:},station_list_details,date_list,outputFolder)    
end