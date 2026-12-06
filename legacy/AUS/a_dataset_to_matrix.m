% Scriped by : Seokhyeon Kim
% Date : 16-06-2015
% Matlab version : R2014b
% Objectives : To make combined matrices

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
inputFolder = 'E:\01.UNSW-PhD\06. Papers\2016\03. SM disaggregation\USA\LPRM_Grid';
fileName = 'LPRM_AMSR2_';
varName = 'sm10';
saveName = 'LPRM_raw';

load('coastline_map.mat'); coastIdx = coastline_map(457:512,1273:1332);  % 0: water, 1: in-land, 2: waterside

dateNumsSM = [];
tempDS_all = single(NaN*ones(56,60,endInd-startInd+1));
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
        eval(['tempDS =', varName,'(457:512,1273:1332)',';']);
        
    else
        tempDS = NaN*ones (56,60);
    end    
    
%     tempMaps = single(NaN*ones(101,233,3));
%     kk = 1
%     for ii = i-1:i+1
%         eval(['inputPath=''',inputFolder,'/',PASS(1,1),'/',...
%             fileName,num2str(date_list(ii,1)),'.mat',''';']);
%         exist_file=exist(inputPath,'file');
%         if exist_file == 2
%             load(inputPath);
%             eval(['tempMap =', varName,'(457:512,1273:1332)',';']);
%             
%         else
%             tempMap = NaN*ones (56,60);
%         end
%         tempMaps(:,:,kk) = tempMap;        
%         kk = kk+1
%     end    
%     tempDS = smoothn(tempMaps,'robust'); tempDS = tempDS(:,:,2);        
    
    % Loading lst and od6
    filePath = 'E:\01.UNSW-PhD\06. Papers\2016\03. SM disaggregation\USA\LPRM_Grid_C';
    eval(['inputLstOd6=''',filePath,'/',PASS(1,1),'/',...
        'LPRM_AMSR2_',num2str(date_list(i,1)),'.mat',''';']);
    exist_file=exist(inputLstOd6,'file');
    if exist_file == 2
        load(inputLstOd6); % 'lst' and 'od6'
        lst = lst(457:512,1273:1332);
        od6 = od6(457:512,1273:1332);        
    else
        lst = NaN*ones (56,60);        
        od6 = NaN*ones (56,60);                
    end
    
    tempDS(lst<273.15 | od6>0.8 | coastIdx~=1) = NaN;    
    tempDS(coastIdx~=1) = NaN;    
    tempDS_all(:,:,k) = single(tempDS); %/100; % /100 only for LPRM
    
    k = k+1;
    
end
eval([saveName,'=tempDS_all',';']);   

saveFileName = [saveName,'.mat'];    
save(saveFileName,[saveName],'-v7.3');

% LPRM_od6_mean = nanmean(LPRM_od6,3);
% saveFileName = [saveName,'_mean.mat'];    
% save(saveFileName,'LPRM_od6_mean','-v7.3');    
% test = LPRM_od6(50,169,:); test = test(:);
% figure;plot(test);


%% MODIS VI
inputFolder = 'MODIS_VI_COA';
saveName = 'EVI';

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

folderList = dir([inputFolder,'/*',saveName,'*.tif']);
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
tempDS_all = single(NaN*ones(56,60,size(yyyyDoy_all,1)));
k = 1;
for i = 1:size(yyyyDoy_all,1)
    yyyy = num2str(yyyyDoy_all(i,1));
    DOY = str2num(yyyy(1,5:7)); % Day of year
    yyyy = str2num(yyyy(1,1:4)); % year
    
    dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
        yyyy==date_list(:,3));
    
    yyyymmdd = date_list(dateIdx,1) % number
    yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
    yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
    
    dateNumsVI = [dateNumsVI;yyyymmdd_datenum];
    
    files = dir([inputFolder,'/*',num2str(yyyyDoy_all(i,1)),'*',saveName,'*.tif']);    
    tempDS = GRIDobj([inputFolder,'/',files(1).name]); tempDS = tempDS.Z; 
    tempDS(tempDS==-3000) = NaN; tempDS = tempDS*0.0001;
    tempDS_all(:,:,k) = single(tempDS);
    
    k = k+1;
    
end

% Scaling VI 0 to 1
maxVI = max(tempDS_all(:)); minVI = min(tempDS_all(:));
tempDS_all = (tempDS_all - min(tempDS_all(:)))./(maxVI-minVI);

eval([saveName,'=tempDS_all',';']);

saveFileName = [saveName,'_COA.mat'];
save(saveFileName,[saveName],'-v7.3');

saveFileName = 'dateNumVI.mat';
save(saveFileName,'dateNumsVI','-v7.3');

%% ERA-Interim Soil temperature

clear; close all; clc;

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
inputFolder = 'E:\01.UNSW-PhD\06. Papers\2016\03. SM disaggregation\USA\ERA_Interim_ST';
fileName = 'ERA_INTERIM_ST_';
varName = 'st';
saveName = 'ERA_st';

load('coastline_map.mat'); coastIdx = coastline_map(457:512,1273:1332);  % 0: water, 1: in-land, 2: waterside

tempDS_all = single(NaN*ones(56,60,endInd-startInd+1));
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
        eval(['tempDS =', varName,'(457:512,1273:1332)',';']);
        
    else
        tempDS = NaN*ones (56,60);
    end    

    tempDS_all(:,:,k) = single(tempDS); %/100; % /100 only for LPRM
    
    k = k+1;
    
end
eval([saveName,'=tempDS_all',';']);   

saveFileName = [saveName,'.mat'];    
save(saveFileName,[saveName],'-v7.3');