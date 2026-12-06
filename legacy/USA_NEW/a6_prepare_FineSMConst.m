% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to disaggregate coarse SM using NDVI

clear; close all; clc;

no_workers = 10; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle

inputVI = [VI,'_',RES];

outputFolder = ['SM_',RES,'_',VI,'_CONST']; % output folder
mkdir(outputFolder) % make the output folder

load('IN_SITU_STN_INFORMATION.mat')
station_coord = cell2mat(inform_stn_all(:,7:8));
station_coord_combined = unique(station_coord,'rows');

load(['Results_',RES,'.mat']) % Dataset_all
para_all.alpha = median(cell2mat(Dataset_all(:,19)),'omitnan');
para_all.wsize = median(cell2mat(Dataset_all(:,20)),'omitnan');
para_all.L = median(cell2mat(Dataset_all(:,22)),'omitnan');

% para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
% para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));
% para_all.L = nanmean(cell2mat(Dataset_all(:,22)));

parpool('local',no_workers);
parfor  stnIdx = 1:size(station_coord_combined,1)
    
    fun_prepare_FineSMConst(RES,stnIdx,...
        station_coord_combined,inform_stn_all,...
        inputVI,para_all,outputFolder)
    
end