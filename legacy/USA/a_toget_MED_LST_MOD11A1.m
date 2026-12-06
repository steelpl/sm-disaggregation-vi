% Scriped by : Seokhyeon Kim
% Date : 21-06-2016
% Matlab version : R2016a
% Objectives : to get MODIS daily LST over grids where any in-situ station exists

clear; close all; clc;

no_workers = 10; % Number of workers for implementing 'parfor' - 20 workers are maximum

RES = 'MED';

MODIS = 'MOD11A1';

load('ERA_st.mat'); % 'st' for filtering MODIS LST

outputFolder=['LST_',RES,'_',MODIS]; % output folder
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
% parpool('local',no_workers);
parfor i=1:no_cases
    
    fun_toget_MED_LST(i,st, RES,MODIS,...
        outputFolder,non_completed)
    
end