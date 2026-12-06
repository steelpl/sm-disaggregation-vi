% Scriped by : Seokhyeon Kim
% Date : 21-06-2016
% Matlab version : R2016a
% Objectives : to combine MOD11A1 and MYD11A1

clear; close all; clc;

no_workers = 20; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'MED';

outputFolder=['LST_',RES,'_combined_daily']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

load('Results_MED_LPRM_NDVI_PRO_1.mat')
no_cases = size(Dataset_all,1);

RowCol = [];
for i=1:no_cases
    
    Row_stn = Dataset_all{i, 1};
    Col_stn = Dataset_all{i, 2};
    
    Row_start = Row_stn - 1; Row_start(Row_start<1) = 1;
    Row_end = Row_stn + 1; Row_end(Row_end>101) = 101;
    
    Col_start = Col_stn - 1; Col_start(Col_start<1) = 1;
    Col_end = Col_stn + 1; Col_end(Col_end>233) = 233;    
    
    for row = Row_start:Row_end
        for col = Col_start:Col_end
            RowCol = [RowCol;row,col];
        end
    end    
    
end

RowCol = unique(RowCol,'rows');

non_completed = {};
for cellIdx = 1:size(RowCol,1)
    
    Row = RowCol(cellIdx,1); Col = RowCol(cellIdx,2);
    
    tempName = ['ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
    filePath = [outputFolder,'/',tempName];
    file_exist_output = exist(filePath, 'file'); 
    
    if file_exist_output ~= 2        
        non_completed = [non_completed; tempName];
    end
    
end

no_cases = length(non_completed);
parpool('local',no_workers);
parfor i=1:no_cases
    tic
    
    fun_combine_MED_LST(i,RES,outputFolder,non_completed)
    
    toc    
end


% clear; close all; clc;
% 
% no_workers = 20; % Number of workers for implementing 'parfor' - 20 workers are maximum
% 
% RES = 'MED';
% 
% load('LPRM_lst_DSC.mat') % LPRM LST 'LPRM_lst'
% 
% inputFolder = 'LST_MED_combined_daily';
% outputFolder=['LST_',RES,'_linear_filled_daily']; % output folder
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
% fullList = dir(inputFolder);
% no_cases = length(fullList);
% non_completed = {};
% for i=3:no_cases    
%     if  ismember(fullList(i).name,completed_fileList) == 0
%         non_completed =...
%             [non_completed; cellstr(fullList(i).name)];
%     end
% end
% 
% no_cases = length(non_completed);
% % parpool('local',no_workers);
% parfor i=1:no_cases
%     
%     fun_toget_MED_LST_linear(i,LPRM_lst,RES,...
%         inputFolder, outputFolder,non_completed)
%     
% end
% 
% 
% clear; close all; clc;
% 
% no_workers = 15; % Number of workers for implementing 'parfor' - 20 workers are maximum
% 
% RES = 'MED';
% 
% load(['StationsDetails_Global','_',RES,'.mat']); % station_list_details
% load(['StationsInGrids_Global','_',RES,'.mat']); % station_indices
% 
% outputFolder=['LST_',RES,'_smoothn_daily']; % output folder
% mkdir(['',outputFolder,'']) % make the output folder
% 
% no_cases = length(station_indices);
% % parpool('local',no_workers);
% parfor i=1:no_cases
%     
%     fun_smoothn_MED_LST(RES, station_indices{i,:},station_list_details,outputFolder)
%     
% end