% Scriped by : Seokhyeon Kim
% Date : 16-06-2015
% Matlab version : R2014b
% Objectives : To make combined matrices

% % %% TRMM
% % 
% % clear; close all; clc;
% % 
% % % To make the list of date from date to date
% % from_year = 2010; to_year = 2020;
% % date_list = FUN_GenDateList(from_year, to_year);
% % 
% % % Start date of timeseries
% % startDate = 20120801; % Input Start Date
% % startInd = find(startDate == date_list(:,1));
% % 
% % % End date of timeseries
% % endDate = 20151231; % Input End Date
% % endInd = find(endDate == date_list(:,1));
% % 
% % % TRMM products
% % inputFolder = 'TRMM';
% % fileName = 'TRMM_';
% % varName = 'P_daily_total';
% % saveName = 'TRMM';
% % saveVarName = 'p';
% % 
% % load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);  % 0: water, 1: in-land, 2: waterside
% % 
% % tempDS_all = single(NaN*ones(101,233,endInd-startInd+1));
% % k = 1;
% % for i = startInd:endInd
% %     k        
% %     eval(['inputPath=''',inputFolder,'/',...
% %         fileName,num2str(date_list(i,1)),'.mat',''';']);
% %     exist_file=exist(inputPath,'file');
% %     if exist_file == 2
% %         load(inputPath);
% %         eval(['tempDS =', varName,'(163:263,221:453)',';']);
% %         
% %     else
% %         tempDS = NaN*ones (101,233);
% %     end        
% % 
% %     tempDS(coastIdx~=1) = NaN;    
% % %     tempDS = imresize(tempDS,25,'nearest');
% %     
% %     tempDS_all(:,:,k) = single(tempDS); 
% %     
% %     k = k+1;
% %     
% % end
% % 
% % eval([saveVarName,'=tempDS_all',';']);   
% % 
% % saveFileName = [saveName,'.mat'];    
% % save(saveFileName,[saveVarName],'-v7.3');
% % 
% % 
% % %% MODIS VI
% % 
% % inputFolder = 'MODIS_VI_COA';
% % saveName = 'EVI';
% % 
% % % To make the list of date from date to date
% % from_year = 2010; to_year = 2020;
% % date_list = FUN_GenDateList(from_year, to_year);
% % 
% % folderList = dir([inputFolder,'/*',saveName,'*.tif']);
% % noCases = length(folderList);
% % 
% % fileList = cell(noCases,1);
% % for i=1:noCases
% %     fileList(i,1) = cellstr(folderList(i).name);
% % end
% % 
% % yyyyDoy_all = cell2mat(fileList);
% % yyyyDoy_all = yyyyDoy_all(:,10:16);
% % yyyyDoy_all = str2num(yyyyDoy_all);
% % yyyyDoy_all = unique(yyyyDoy_all);
% % 
% % dateNumsVI = [];
% % tempDS_all = single(NaN*ones(101,233,size(yyyyDoy_all,1)));
% % k = 1;
% % for i = 1:size(yyyyDoy_all,1)
% %     yyyy = num2str(yyyyDoy_all(i,1));
% %     DOY = str2num(yyyy(1,5:7)); % Day of year
% %     yyyy = str2num(yyyy(1,1:4)); % year
% %     
% %     dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
% %         yyyy==date_list(:,3));
% %     
% %     yyyymmdd = date_list(dateIdx,1) % number
% %     yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
% %     yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
% %     
% %     dateNumsVI = [dateNumsVI;yyyymmdd_datenum];
% %     
% %     files = dir([inputFolder,'/*',num2str(yyyyDoy_all(i,1)),'*','Quality','*.tif']);
% %     tempQC = GRIDobj([inputFolder,'/',files(1).name]); tempQC = uint16(tempQC.Z);
% %     tempQC = dec2bin(tempQC,16);
% %     
% %     tempQC_All = tempQC(:,15:16); tempQC_All = bin2dec(tempQC_All);
% %     %     tempQC_All = reshape(tempQC_All, 2525, 5825);
% %     tempQC_VI = tempQC(:,11:14); tempQC_VI = bin2dec(tempQC_VI);
% %     %     tempQC_VI = reshape(tempQC_VI, 101, 233);    
% %     
% %     qualChk = uint16(zeros(size(tempQC,1),1));
% %     qualChk(tempQC_VI <= 12) = 1; % good quality
% %     qualChk = reshape(qualChk, 101, 233);
% % %     qualChk = reshape(qualChk, 2525, 5825);
% %     
% %     files = dir([inputFolder,'/*',num2str(yyyyDoy_all(i,1)),'*',saveName,'*.tif']);    
% %     tempDS = GRIDobj([inputFolder,'/',files(1).name]); tempDS = tempDS.Z; 
% %     tempDS(tempDS==-3000 | qualChk ~=1) = NaN; tempDS = tempDS*0.0001;
% %     tempDS(tempDS<0) = NaN;
% %     tempDS_all(:,:,k) = single(tempDS);
% %     
% %     k = k+1;
% %     
% % end
% % 
% % % % Scaling VI 0 to 1
% % % maxVI = max(tempDS_all(:)); minVI = min(tempDS_all(:));
% % % tempDS_all = (tempDS_all - minVI)./(maxVI-minVI);
% % 
% % eval([saveName,'=tempDS_all',';']);
% % 
% % saveFileName = [saveName,'_COA.mat'];
% % save(saveFileName,[saveName],'-v7.3');
% % 
% % saveFileName = 'dateNumVI.mat';
% % save(saveFileName,'dateNumsVI','-v7.3');
% % 
% % %% MODIS 8day LST
% % 
% % inputFolder = 'MODIS_LST_MED_8day';
% % saveName = 'MODIS_LST';
% % saveVarName = 'lst';
% % 
% % % To make the list of date from date to date
% % date_list = FUN_GenDateList(2010, 2020);
% % 
% % folderList = dir([inputFolder,'/*','LST','*.tif']);
% % noCases = length(folderList);
% % 
% % fileList = cell(noCases,1);
% % for i=1:noCases
% %     fileList(i,1) = cellstr(folderList(i).name);
% % end
% % 
% % yyyyDoy_all = cell2mat(fileList);
% % yyyyDoy_all = yyyyDoy_all(:,10:16);
% % yyyyDoy_all = str2num(yyyyDoy_all);
% % yyyyDoy_all = unique(yyyyDoy_all);
% % 
% % dateNumsLST = [];
% % tempDS_all = single(NaN*ones(2525,5825,size(yyyyDoy_all,1)));
% % k = 1;
% % for i = 1:size(yyyyDoy_all,1)
% %     tic
% %     
% %     yyyy = num2str(yyyyDoy_all(i,1));
% %     DOY = str2num(yyyy(1,5:7)); % Day of year
% %     yyyy = str2num(yyyy(1,1:4)); % year
% %     
% %     dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
% %         yyyy==date_list(:,3));
% %     
% %     yyyymmdd = date_list(dateIdx,1) % number
% %     yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
% %     yyyymmdd_datenum  = yyyymmdd_datenum+3.5;
% %     
% %     dateNumsLST = [dateNumsLST;yyyymmdd_datenum];
% %     
% %     files = dir([inputFolder,'/*',num2str(yyyyDoy_all(i,1)),'*','LST','*.tif']);
% %     tempLST = NaN*ones(2525,5825);
% %     if isempty(files) ~=1
% %         
% %         files = dir([inputFolder,'/*',num2str(yyyyDoy_all(i,1)),'*','QC','*.tif']);
% %         tempQC = GRIDobj([inputFolder,'/',files(1).name]); tempQC = tempQC.Z;
% %         tempQC = dec2bin(tempQC,8);
% %         
% %         tempQC_All = tempQC(:,1:2); tempQC_All = bin2dec(tempQC_All);
% %         %         tempQC12 = reshape(tempQC12, 2525, 5825);
% %         %         tempQC34 = tempQC(:,3:4); tempQC34 = bin2dec(tempQC34);
% %         %         tempQC34 = reshape(tempQC34, 2525, 5825);
% %         
% %         qualChk = int8(zeros(size(tempQC,1),1));
% %         qualChk(tempQC_All == 0) = 1; % good quality
% %         qualChk = reshape(qualChk, 2525, 5825);
% %         
% %         files = dir([inputFolder,'/*',num2str(yyyyDoy_all(i,1)),'*','LST','*.tif']);
% %         tempLST = GRIDobj([inputFolder,'/',files(1).name]); tempLST = tempLST.Z;
% %         tempLST(tempLST==0 | tempLST<7500 | tempLST>65535 | qualChk==0) = NaN;
% %         tempLST = tempLST*0.02;
% %         
% % %         try
% % %             [tempLST,~,~] = deleteoutliers(tempLST(:),0.05,1); % To remove outliers which is out of 95% confidence level
% % %             tempLST = reshape(tempLST,2525,5825);
% % %         catch
% % %             tempLST = NaN*ones(2525,5825);
% % %             
% % %         end
% %         
% %     end
% %     
% %     tempDS_all(:,:,k) = single(tempLST);      
% %     
% %     k = k+1;
% %     
% %     toc    
% % end
% % 
% % eval([saveVarName,'=tempDS_all',';']);
% % 
% % saveFileName = [saveName,'_MED_8day.mat'];
% % save(saveFileName,[saveVarName],'-v7.3');
% % 
% % saveFileName = 'dateNumMODIS_LST_8day.mat';
% % save(saveFileName,'dateNumsLST','-v7.3');
% % 
% % %% MODIS daily LST
% % 
% % inputFolder = 'MODIS_LST_MED';
% % saveName = 'MODIS_LST';
% % saveVarName = 'lst';
% % 
% % % To make the list of date from date to date
% % from_year = 2010; to_year = 2020;
% % date_list = FUN_GenDateList(from_year, to_year);
% % 
% % % Start date of timeseries
% % startDate = 20120801; % Input Start Date
% % startInd = find(startDate == date_list(:,1));
% % 
% % % End date of timeseries
% % endDate = 20151231; % Input End Date
% % endInd = find(endDate == date_list(:,1));
% % 
% % k = 1;
% % tempDS_all = single(NaN*ones(2525,5825,endInd-startInd+1));
% % for i = startInd:endInd
% %     tic
% %     disp(num2str(date_list(i,1))); % yyyymmdd
% %     if num2str(date_list(i,3)) >= 100
% %         yyyyDoy = [num2str(date_list(i,3)),num2str(date_list(i,3))];
% %     elseif num2str(date_list(i,3)) < 100
% %         yyyyDoy = [num2str(date_list(i,3)),'0',num2str(date_list(i,3))];
% %     end
% %     
% %     files = dir([inputFolder,'/*',yyyyDoy,'*','LST','*.tif']);    
% %     tempLST = NaN*ones(2525,5825);
% %     if isempty(files) ~=1        
% %         
% %         files = dir([inputFolder,'/*',yyyyDoy,'*','QC','*.tif']);
% %         tempQC = GRIDobj([inputFolder,'/',files(1).name]); tempQC = tempQC.Z;
% %         tempQC = dec2bin(tempQC);
% %         
% %         tempQC_All = tempQC(:,1:2); tempQC_All = bin2dec(tempQC_All);
% %         %     tempQC12 = reshape(tempQC12, 2525, 5825);
% %         tempQC_VI = tempQC(:,3:4); tempQC_VI = bin2dec(tempQC_VI);
% %         %     tempQC34 = reshape(tempQC34, 2525, 5825);
% %         
% %         qualChk = int8(zeros(size(tempQC,1),1));
% %         qualChk(tempQC_All == 0 & tempQC_VI == 0) = 1; % good quality
% %         qualChk = reshape(qualChk, 2525, 5825);
% %         
% %         files = dir([inputFolder,'/*',yyyyDoy,'*','LST','*.tif']);
% %         tempLST = GRIDobj([inputFolder,'/',files(1).name]); tempLST = tempLST.Z;
% %         tempLST(tempLST==0 | tempLST<7500 | tempLST>65535 | qualChk==0) = NaN;
% %         tempLST = tempLST*0.02;
% %     end
% %     
% %     tempDS_all(:,:,k) = single(tempLST);
% %     
% %     k = k+1;
% %     toc
% % end
% % 
% % eval([saveVarName,'=tempDS_all',';']);
% % 
% % saveFileName = [saveName,'_MED_daily.mat'];
% % save(saveFileName,[saveVarName],'-v7.3');
% 
%% SM

clear; close all; clc;

PASS = 'DSC'; 

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start date of timeseries
startDate = 20120801; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20151231; % Input End Date
endInd = find(endDate == date_list(:,1));

% AMSR2 products
inputFolder = 'LPRM_Grid_LST';
fileName = 'LPRM_AMSR2_';
varName = 'lst';
saveName = 'LPRM_lst_DSC_full';
saveVarName = 'lst';

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);  % 0: water, 1: in-land, 2: waterside

dateNumsSM = [];
tempDS_all = single(NaN*ones(101,233,endInd-startInd+1));
k = 1;
for i = startInd:endInd
    k    
    yyyymmdd = date_list(i,1) % number
    yyyymmdd_datenum = datenum([num2str(yyyymmdd),'013000'],'yyyymmddHHMMSS');
    
    dateNumsSM = [dateNumsSM;yyyymmdd_datenum];    
    eval(['inputPath=''',inputFolder,'/',PASS(1,1),'/',...
        fileName,num2str(date_list(i,1)),'.mat',''';']);
    exist_file=exist(inputPath,'file');
    if exist_file == 2
        load(inputPath);
        eval(['tempDS =', varName,'(163:263,221:453)',';']);
        
    else
        tempDS = NaN*ones (101,233);
    end    
    
%     tempMaps = single(NaN*ones(101,233,3));
%     kk = 1
%     for ii = i-1:i+1
%         eval(['inputPath=''',inputFolder,'/',PASS(1,1),'/',...
%             fileName,num2str(date_list(ii,1)),'.mat',''';']);
%         exist_file=exist(inputPath,'file');
%         if exist_file == 2
%             load(inputPath);
%             eval(['tempMap =', varName,'(163:263,221:453)',';']);
%             
%         else
%             tempMap = NaN*ones (101,233);
%         end
%         tempMaps(:,:,kk) = tempMap;        
%         kk = kk+1
%     end    
%     tempDS = smoothn(tempMaps,'robust'); tempDS = tempDS(:,:,2);        
    
%     % Loading lst and od6
%     eval(['inputLstOd6=''','LPRM_Grid_C/',PASS(1,1),'/',...
%         'LPRM_AMSR2_',num2str(date_list(i,1)),'.mat',''';']);
%     exist_file=exist(inputLstOd6,'file');
%     if exist_file == 2
%         load(inputLstOd6); % 'lst' and 'od6'
%         lst = lst(163:263,221:453);
%         od6 = od6(163:263,221:453);        
%     else
%         lst = NaN*ones (101,233);        
%         od6 = NaN*ones (101,233);                
%     end
%     
%     tempDS(lst<273.15 | od6>0.8 | coastIdx~=1) = NaN;    
%     tempDS(coastIdx~=1) = NaN;    
    tempDS_all(:,:,k) = single(tempDS); %/100; % /100 only for LPRM
    
    k = k+1;
    
end
eval([saveVarName,'=tempDS_all',';']);   

saveFileName = [saveName,'.mat'];    
save(saveFileName,[saveVarName],'-v7.3');

% LPRM_od6_mean = nanmean(LPRM_od6,3);
% saveFileName = [saveName,'_mean.mat'];    
% save(saveFileName,'LPRM_od6_mean','-v7.3');    
% test = LPRM_od6(50,169,:); test = test(:);
% figure;plot(test);





%% ERA-Interim Soil temperature

clear; close all; clc;

% To make the list of date from date to date
from_year = 2001; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start date of timeseries
startDate = 20090101; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20111231; % Input End Date
endInd = find(endDate == date_list(:,1));

% Product to be combined
inputFolder = 'D:\02.Modified\ESA CCI SM';
fileName = 'ESA_CCI_SM_';
varName = 'sm';
saveName = 'ESA_CCI_SM';

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);  % 0: water, 1: in-land, 2: waterside

tempDS_all = single(NaN*ones(101,233,endInd-startInd+1));
k = 1;
for i = startInd:endInd
    k    
    yyyymmdd = date_list(i,1) % number
    yyyymmdd_datenum = datenum([num2str(yyyymmdd),'013000'],'yyyymmddHHMMSS');
        
    eval(['inputPath=''',inputFolder,'/',...
        fileName,num2str(date_list(i,1)),'.mat',''';']);
    exist_file=exist(inputPath,'file');
    if exist_file == 2
        load(inputPath);
        eval(['tempDS =', varName,'(163:263,221:453)',';']);
        
    else
        tempDS = NaN*ones (101,233);
    end    

    tempDS_all(:,:,k) = single(tempDS); %/100; % /100 only for LPRM
    
    k = k+1;
    
end
eval([saveName,'=tempDS_all',';']);   

saveFileName = [saveName,'.mat'];    
save(saveFileName,[saveName],'-v7.3');


