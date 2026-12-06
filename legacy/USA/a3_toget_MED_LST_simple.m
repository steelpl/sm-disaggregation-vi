% Scriped by : Seokhyeon Kim
% Date : 21-06-2016
% Matlab version : R2016a
% Objectives : to get MODIS daily LST over grids where any in-situ station exists

clear; close all; clc;

no_workers = 10; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'MED';

% load('Results_MED_LPRM_NDVI_MEM_const30_1.mat')
load('LPRM_lst_DSC.mat')

inputFolder = 'LST_MED_combined_daily';
outputFolder=['LST_',RES,'_neigh_filled_daily_simplest']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

fullList = dir('NDVI_MED_smoothn_daily');
no_cases = length(fullList);
non_completed = {};
for i=3:no_cases    
    if  ismember(fullList(i).name,completed_fileList) == 0
        non_completed =...
            [non_completed; cellstr(fullList(i).name)];
    end
end

% no_cases = length(Dataset_all);
% non_completed = {};
% for i=1:no_cases    
%     tempName = ['ROW_',num2str(Dataset_all{i, 1}),'_COL_',num2str(Dataset_all{i, 2}),'.mat'];
%     if  ismember(tempName,completed_fileList) == 0
%         non_completed =...
%             [non_completed; cellstr(tempName)];
%     end
% end

no_cases = length(non_completed);
parpool('local',no_workers);
parfor i=1:no_cases
    
    fun_toget_MED_LST_simple(i,RES,inputFolder, outputFolder,non_completed,LPRM_lst)
    
end


% clear; close all; clc;
% 
% no_workers = 13; % Number of workers for implementing 'parfor' - 20 workers are maximum
% 
% RES = 'MED';
% 
% load('ListAllStations.mat')
% load('LPRM_lst_DSC.mat')
% 
% inputFolder = 'LST_MED_combined_daily';
% outputFolder=['LST_',RES,'_neigh_filled_daily_simplest']; % output folder
% mkdir(['',outputFolder,'']) % make the output folder
% 
% finishList = dir(outputFolder);
% no_cases = length(finishList);
% completed_fileList = cell(no_cases-2,1); % full list
% for i=3:no_cases
%     completed_fileList(i-2,1) = cellstr(finishList(i).name);
%     
% end
% 
% no_cases = length(Dataset_all);
% non_completed = {};
% for i=1:no_cases    
%     tempName = ['ROW_',num2str(Dataset_all{i, 1}),'_COL_',num2str(Dataset_all{i, 2}),'.mat'];
%     if  ismember(tempName,completed_fileList) == 0
%         non_completed =...
%             [non_completed; cellstr(tempName)];
%     end
% end
% 
% no_cases = length(non_completed);
% parpool('local',no_workers);
% parfor i=1:no_cases
%     
%     fun_toget_MED_LST_simple(i,RES,inputFolder, outputFolder,non_completed,LPRM_lst)
%     
% end