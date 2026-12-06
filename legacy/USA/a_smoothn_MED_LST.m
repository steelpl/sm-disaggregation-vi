% Scriped by : Seokhyeon Kim
% Date : 21-06-2016
% Matlab version : R2016a
% Objectives : to combine MOD11A1 and MYD11A1

clear; close all; clc;

no_workers = 15; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'MED';

load(['StationsDetails_Global','_',RES,'.mat']); % station_list_details
load(['StationsInGrids_Global','_',RES,'.mat']); % station_indices

outputFolder=['LST_',RES,'_smoothn_daily']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

no_cases = length(station_indices);
% parpool('local',no_workers);
parfor i=1:no_cases
    
    fun_smoothn_MED_LST(RES, station_indices{i,:},station_list_details,outputFolder)
    
end