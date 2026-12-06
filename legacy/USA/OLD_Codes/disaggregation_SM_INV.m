% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : to apply disaggregation method over grids where any in-situ
% station exists

clear; close all; clc;

min_obs = 100; % minimum number of paired observations b/w RS and in-situ
no_workers = 5; % Number of workers for implementing 'parfor' 

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

outputFolder=['FINE_SM_',SM,'_',VI,'_INV']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

cellSizeCoarse = 0.25; % in degree
cellSizeFine = 0.002604344781574; % in degree
cellSizeRatio =cellSizeCoarse/cellSizeFine;

% To make the list of date from date to date
startDate = 20130101; % Start date of processing
endDate = 20151231; % End date of processing

% Read folders under INSU_SM_Filtered folder
folderList = dir('INSU_SM');
no_stations = length(folderList);

% Save station names from the folder list
stationList = cell(no_stations-2,1);
for i=3:no_stations
    stationList(i-2,1) = cellstr(folderList(i).name);
    
end

% To make list of stations
no_stations = length(stationList);
station_list_details = {};
for i=1:no_stations
    sm_fileFilter = ['INSU_SM/',char(stationList{i,1})];
    sm_fileStruct = dir(sm_fileFilter);
    
    sm_fileName = sm_fileStruct.name;
    eval(['sm_Fullfilename =''','INSU_SM/', sm_fileName,''';']);
    load(sm_Fullfilename);
    
    latStn = VAR.Station{1, 2};
    lonStn = VAR.Station{1, 3};
    
    if lonStn >=-125 && lonStn <=-66.7486 &&...
            latStn >=24.2483 && latStn <=49.5 % to be within the box boundary
        
        ROW_stn = ceil(((49.5-latStn)/cellSizeCoarse));
        COL_stn = ceil(((125+lonStn)/cellSizeCoarse));
        
        row_stn = ceil(((49.5-latStn)/cellSizeFine));
        rowStart_region = ceil(cellSizeRatio*floor(row_stn/cellSizeRatio));
        i_stn = ceil(row_stn-cellSizeRatio*floor(row_stn/cellSizeRatio));
        
        col_stn = ceil(((125+lonStn)/cellSizeFine));
        colStart_region = ceil(cellSizeRatio*floor(col_stn/cellSizeRatio));
        j_stn = ceil(col_stn-cellSizeRatio*floor(col_stn/cellSizeRatio));
        
        station_list_details = [station_list_details; VAR.Station,...
            ROW_stn,COL_stn,row_stn,col_stn,...
            rowStart_region,colStart_region,i_stn,j_stn]; % To be memorized
        
    end
end

save_filename = 'StationsDetails_Global.mat';
save(save_filename,'station_list_details','-v7.3');

% To combine stations in a same cell
station_coord = [];
for i=1:size(station_list_details,1)
    ROW_stn = ceil(((90-station_list_details{i,2})/cellSizeCoarse));
    COL_stn = ceil(((180+station_list_details{i,3})/cellSizeCoarse));
    
    station_coord =[station_coord; ROW_stn, COL_stn];
    
end

station_coord_combined = unique(station_coord,'rows');

no_com_stations = length(station_coord_combined);
station_indices = {};
for i=1:no_com_stations
    stn_ind = find(station_coord_combined(i,1) == station_coord (:,1) &...
        station_coord_combined(i,2) == station_coord (:,2));
    no_stn = length(stn_ind);
    
    station_indices = [station_indices;stn_ind]; % To be memorized
    
end

save_filename = 'StationsInGrids_Global.mat';
save(save_filename,'station_indices','-v7.3');

no_cases = length(station_indices);
% parpool('local',no_workers);
parfor i=1:no_cases
    tic
    fun_disaggregation_SM_INV(SM,VI,station_indices{i,:},station_list_details,...
        outputFolder,min_obs,startDate,endDate)
    toc    
end


clear; close all; clc;

min_obs = 100; % minimum number of paired observations b/w RS and in-situ
no_workers = 5; % Number of workers for implementing 'parfor' 

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'EVI'; % 'NDVI' or 'EVI'

outputFolder=['FINE_SM_',SM,'_',VI,'_INV']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

cellSizeCoarse = 0.25; % in degree
cellSizeFine = 0.002604344781574; % in degree
cellSizeRatio =cellSizeCoarse/cellSizeFine;

% To make the list of date from date to date
startDate = 20130101; % Start date of processing
endDate = 20151231; % End date of processing

% Read folders under INSU_SM_Filtered folder
folderList = dir('INSU_SM');
no_stations = length(folderList);

% Save station names from the folder list
stationList = cell(no_stations-2,1);
for i=3:no_stations
    stationList(i-2,1) = cellstr(folderList(i).name);
    
end

% To make list of stations
no_stations = length(stationList);
station_list_details = {};
for i=1:no_stations
    sm_fileFilter = ['INSU_SM/',char(stationList{i,1})];
    sm_fileStruct = dir(sm_fileFilter);
    
    sm_fileName = sm_fileStruct.name;
    eval(['sm_Fullfilename =''','INSU_SM/', sm_fileName,''';']);
    load(sm_Fullfilename);
    
    latStn = VAR.Station{1, 2};
    lonStn = VAR.Station{1, 3};
    
    if lonStn >=-125 && lonStn <=-66.7486 &&...
            latStn >=24.2483 && latStn <=49.5 % to be within the box boundary
        
        ROW_stn = ceil(((49.5-latStn)/cellSizeCoarse));
        COL_stn = ceil(((125+lonStn)/cellSizeCoarse));
        
        row_stn = ceil(((49.5-latStn)/cellSizeFine));
        rowStart_region = ceil(cellSizeRatio*floor(row_stn/cellSizeRatio));
        i_stn = ceil(row_stn-cellSizeRatio*floor(row_stn/cellSizeRatio));
        
        col_stn = ceil(((125+lonStn)/cellSizeFine));
        colStart_region = ceil(cellSizeRatio*floor(col_stn/cellSizeRatio));
        j_stn = ceil(col_stn-cellSizeRatio*floor(col_stn/cellSizeRatio));
        
        station_list_details = [station_list_details; VAR.Station,...
            ROW_stn,COL_stn,row_stn,col_stn,...
            rowStart_region,colStart_region,i_stn,j_stn]; % To be memorized
        
    end
end

save_filename = 'StationsDetails_Global.mat';
save(save_filename,'station_list_details','-v7.3');

% To combine stations in a same cell
station_coord = [];
for i=1:size(station_list_details,1)
    ROW_stn = ceil(((90-station_list_details{i,2})/cellSizeCoarse));
    COL_stn = ceil(((180+station_list_details{i,3})/cellSizeCoarse));
    
    station_coord =[station_coord; ROW_stn, COL_stn];
    
end

station_coord_combined = unique(station_coord,'rows');

no_com_stations = length(station_coord_combined);
station_indices = {};
for i=1:no_com_stations
    stn_ind = find(station_coord_combined(i,1) == station_coord (:,1) &...
        station_coord_combined(i,2) == station_coord (:,2));
    no_stn = length(stn_ind);
    
    station_indices = [station_indices;stn_ind]; % To be memorized
    
end

save_filename = 'StationsInGrids_Global.mat';
save(save_filename,'station_indices','-v7.3');

no_cases = length(station_indices);
% parpool('local',no_workers);
parfor i=1:no_cases
    tic
    fun_disaggregation_SM_INV(SM,VI,station_indices{i,:},station_list_details,...
        outputFolder,min_obs,startDate,endDate)
    toc    
end

