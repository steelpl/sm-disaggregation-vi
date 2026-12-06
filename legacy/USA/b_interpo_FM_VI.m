% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : to apply disaggregation method over grids where any in-situ
% station exists

clear; close all; clc;

no_workers = 20; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'MED';

% MODIS VI to be interploated
VI = 'NDVI'; % 'NDVI' or 'EVI'

load(['StationsDetails_Global','_',RES,'.mat']); % station_list_details
load(['StationsInGrids_Global','_',RES,'.mat']); % station_indices

outputFolder=[VI,'_',RES,'_smoothn_daily']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

no_cases = length(station_indices);
parpool('local',no_workers);
parfor i=1:no_cases
    
    fun_interpo_FM_VI(RES,VI,...
        station_indices{i,:},station_list_details,outputFolder)
    
end