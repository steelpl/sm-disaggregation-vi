% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : to apply disaggregation method over grids where any in-situ
% station exists

clear; close all; clc;

min_obs = 40; % minimum number of paired observations b/w RS and in-situ
no_workers = 10; % Number of workers for implementing 'parfor' 
k = 10;
thR = 0;

% Spatial resolution
RES = 'MED'; % 'FINE' (250 m) or 'MED' (1 km)

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% VTCI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', '_INT', []

if 10<= thR && thR <100
    outputFolder=[RES,'_SM_',SM,'_',VI,'_PRO_VTCI_ClearDay',VTYP,'_0',num2str(thR)]; % output folder
elseif thR <10
    outputFolder=[RES,'_SM_',SM,'_',VI,'_PRO_VTCI_ClearDay',VTYP,'_00',num2str(thR)]; % output folder
elseif thR ==100
    outputFolder=[RES,'_SM_',SM,'_',VI,'_PRO_VTCI_ClearDay',VTYP,'_',num2str(thR)]; % output folder
end
mkdir(['',outputFolder,'']) % make the output folder

cellSizeCoarse = 0.25; % in degree

if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
    cellSizeFine = 0.002604344781574; % in degree
    
elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
    cellSizeFine = 0.01; % in degree
    
end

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
    
    if isempty(VAR.SOIL) ~= 1
        ClayStn = VAR.SOIL(1,2);
        SandStn = VAR.SOIL(3,2);
        SiltStn = 100 - (ClayStn+SandStn);
        
    else
        ClayStn = NaN;
        SandStn = NaN;
        SiltStn = NaN;
        
    end
    
    if lonStn >=-125 && lonStn <=-66.7486 &&...
            latStn >=24.2483 && latStn <=49.5 % to be within the box boundary
        
        ROW_stn = ceil(((49.5-latStn)/cellSizeCoarse));
        COL_stn = ceil(((125+lonStn)/cellSizeCoarse));
        
        row_stn = ceil(((49.5-latStn)/cellSizeFine));
        rowStart_region = (ROW_stn-1)*cellSizeRatio+1;
        i_stn = row_stn - rowStart_region+1;
        
        col_stn = ceil(((125+lonStn)/cellSizeFine));
        colStart_region = (COL_stn-1)*cellSizeRatio+1;
        j_stn = col_stn - colStart_region+1;
        
        station_list_details = [station_list_details; VAR.Station,...
            ROW_stn,COL_stn,row_stn,col_stn,...
            rowStart_region,colStart_region,i_stn,j_stn,ClayStn,SandStn,SiltStn]; % To be memorized
        
    end
end

save_filename = ['StationsDetails_Global_',RES,'.mat'];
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

save_filename = ['StationsInGrids_Global_',RES,'.mat'];
save(save_filename,'station_indices','-v7.3');

no_cases = length(station_indices);
% parpool('local',20);
parfor i = 1:no_cases %29
    tic
    
    fun_disagg_SM_VTCI_ClearDay(RES,SM,VI,VTYP,...
        station_indices{i,:},station_list_details,outputFolder,min_obs, startDate,endDate,k,thR)
    
    toc    
end