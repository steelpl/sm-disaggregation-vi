clear; close all; clc

no_workers = 20; % Number of workers for implementing 'parfor'

% Spatial resolution
RES = 'MED'; % 'FINE' (250 m) or 'MED' (1 km)

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% VTCI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', []

load('VmaxTminT_NDVI_GRID_simplest.mat'); % 'VT'
load('MODIS_lst_smoothn_simplest.mat')
load('NDVI_COA_smoothn_daily.mat')
load('VTCI_NDVI_GRID_COA_simplest.mat')

inputFolderLST = 'LST_MED_MYD11A1'; % to use only clearday data
inputFolderVI = [VI,'_',RES,'_smoothn_daily'];

outputFolder = [VI,'_VTCI',VTYP,'_',RES,'_daily','_ClearDay']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

fullList = dir(inputFolderLST);
no_cases = length(fullList);
non_completed = {};
for i=3:no_cases    
    if  ismember(fullList(i).name,completed_fileList) == 0
        non_completed =...
            [non_completed; cellstr(fullList(i).name)];
    end
end

no_cases = length(non_completed);
% parpool('local',no_workers);
parfor i = 1:no_cases
    
    fun_toget_MED_VTCI_ClearDay(i,inputFolderLST, inputFolderVI,outputFolder,...
        non_completed,VT,lst_smoothn,ndvi,vtci)
    
end