% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare MODIS VI at both scales

%% COA

clear; close all; clc;

no_workers = 10; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'COA'; % Spatial resolution'COA' , 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle

outputFolder=[VI,'_',RES]; % output folder
mkdir(['',outputFolder,'']) % make the output folder

load('IN_SITU_STN_INFORMATION.mat')
station_coord = cell2mat(inform_stn_all(:,7:8));
station_coord_combined = unique(station_coord,'rows');

% To make the list of date from date to date
from_year = 2001; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Input Start Date
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % Input End Date

% (1) Reading fine VI at grid where the station is
inputVI = ['MODIS_VI_',RES];

folderList = dir([inputVI,'/*',VI,'*.tif']);
noCases = length(folderList);

fileList = cell(noCases,1);
for i=1:noCases
    fileList(i,1) = cellstr(folderList(i).name);
end

yyyyDoy_all = cell2mat(fileList);
yyyyDoy_all = yyyyDoy_all(:,10:16);
yyyyDoy_all = str2num(yyyyDoy_all);
yyyyDoy_all = unique(yyyyDoy_all);

dateNumsVI = [];
for i = 1:size(yyyyDoy_all,1)
    
    yyyy = num2str(yyyyDoy_all(i,1));
    DOY = str2num(yyyy(1,5:7)); % Day of year
    yyyy = str2num(yyyy(1,1:4)); % year
    
    dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
        yyyy==date_list(:,3));
    
    yyyymmdd = date_list(dateIdx,1); % number
    yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
    yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
    
    dateNumsVI = [dateNumsVI;yyyymmdd_datenum];
    
end

parpool('local',no_workers);
parfor stnIdx = 1:size(station_coord_combined,1)
    
   fun_prepare_VI(RES,VI, stnIdx,startDate,yyyyDoy_all,...
       station_coord_combined,inform_stn_all,...
    dateNumsVI, inputVI, outputFolder)
    
end

%% MED

clear; close all; clc;

no_workers = 20; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'MED'; % Spatial resolution'COA' , 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle

outputFolder=[VI,'_',RES]; % output folder
mkdir(['',outputFolder,'']) % make the output folder

load('IN_SITU_STN_INFORMATION.mat')
station_coord = cell2mat(inform_stn_all(:,7:8));
station_coord_combined = unique(station_coord,'rows');

% To make the list of date from date to date
from_year = 2001; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Input Start Date
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % Input End Date

% (1) Reading fine VI at grid where the station is
inputVI = ['MODIS_VI_',RES];

folderList = dir([inputVI,'/*',VI,'*.tif']);
noCases = length(folderList);

fileList = cell(noCases,1);
for i=1:noCases
    fileList(i,1) = cellstr(folderList(i).name);
end

yyyyDoy_all = cell2mat(fileList);
yyyyDoy_all = yyyyDoy_all(:,10:16);
yyyyDoy_all = str2num(yyyyDoy_all);
yyyyDoy_all = unique(yyyyDoy_all);

dateNumsVI = [];
for i = 1:size(yyyyDoy_all,1)
    
    yyyy = num2str(yyyyDoy_all(i,1));
    DOY = str2num(yyyy(1,5:7)); % Day of year
    yyyy = str2num(yyyy(1,1:4)); % year
    
    dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
        yyyy==date_list(:,3));
    
    yyyymmdd = date_list(dateIdx,1); % number
    yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
    yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
    
    dateNumsVI = [dateNumsVI;yyyymmdd_datenum];
    
end

% parpool('local',no_workers);
parfor stnIdx = 1:size(station_coord_combined,1)
    
   fun_prepare_VI(RES,VI, stnIdx,startDate,yyyyDoy_all,...
       station_coord_combined,inform_stn_all,...
    dateNumsVI, inputVI, outputFolder)
    
end

%% FINE

clear; close all; clc;

no_workers = 20; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'FINE'; % Spatial resolution'COA' , 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle

outputFolder=[VI,'_',RES]; % output folder
mkdir(['',outputFolder,'']) % make the output folder

load('IN_SITU_STN_INFORMATION.mat')
station_coord = cell2mat(inform_stn_all(:,7:8));
station_coord_combined = unique(station_coord,'rows');

% To make the list of date from date to date
from_year = 2001; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Input Start Date
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % Input End Date

% (1) Reading fine VI at grid where the station is
inputVI = ['MODIS_VI_',RES];

folderList = dir([inputVI,'/*',VI,'*.tif']);
noCases = length(folderList);

fileList = cell(noCases,1);
for i=1:noCases
    fileList(i,1) = cellstr(folderList(i).name);
end

yyyyDoy_all = cell2mat(fileList);
yyyyDoy_all = yyyyDoy_all(:,10:16);
yyyyDoy_all = str2num(yyyyDoy_all);
yyyyDoy_all = unique(yyyyDoy_all);

dateNumsVI = [];
for i = 1:size(yyyyDoy_all,1)
    
    yyyy = num2str(yyyyDoy_all(i,1));
    DOY = str2num(yyyy(1,5:7)); % Day of year
    yyyy = str2num(yyyy(1,1:4)); % year
    
    dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
        yyyy==date_list(:,3));
    
    yyyymmdd = date_list(dateIdx,1); % number
    yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
    yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
    
    dateNumsVI = [dateNumsVI;yyyymmdd_datenum];
    
end

% parpool('local',no_workers);
parfor stnIdx = 1:size(station_coord_combined,1)
    
   fun_prepare_VI(RES,VI, stnIdx,startDate,yyyyDoy_all,...
       station_coord_combined,inform_stn_all,...
    dateNumsVI, inputVI, outputFolder)
    
end