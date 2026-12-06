% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to disaggregate coarse SM using NDVI

clear; close all; clc;

no_workers = 20; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle

inputPara = [VI,'_PARA'];
inputVI = [VI,'_',RES];

outputFolder = ['SM_',RES,'_',VI]; % output folder
mkdir(outputFolder) % make the output folder

load('IN_SITU_STN_INFORMATION.mat')
station_coord = cell2mat(inform_stn_all(:,7:8));
station_coord_combined = unique(station_coord,'rows');

% parpool('local',no_workers);
parfor  stnIdx = 1:size(station_coord_combined,1)
    
    fun_prepare_FineSM(RES,stnIdx,...
        station_coord_combined,inform_stn_all,...
        inputVI,inputPara,outputFolder)
    
end