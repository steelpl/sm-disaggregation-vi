% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare coarse SM data

%% CCI SM case

clear; close all; clc;

inputFolder='D:\02.Modified\ESA CCI SM'; % input folder of coarse SM

a = 41.00; b = 41.75; % Latitude boundary
c = -5.75; d = -5.00; % Longitude boundary

row_start = (90-b)/0.25+1; row_end = (90-a)/0.25;
col_start = (180+c)/0.25+1; col_end = (180+d)/0.25;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc_crop = tc(row_start:row_end, col_start:col_end);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf_crop = wf(row_start:row_end, col_start:col_end);

sinceDate =datenum('1970-01-01 00:00:00','yyyy-mm-dd HH:MM:SS');

% To make the list of date from date to date
from_year = 2001; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start / end date of timeseries
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Input Start Date
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % Input End Date

sm_all = single(NaN(720,1440,endInd-startInd+1));
obstime_all = single(NaN(720,1440,endInd-startInd+1));
k = 1;
for i = startInd:endInd
    yearmmdd = date_list(i,1); % Number
    yyyymmdd=num2str(yearmmdd); % String    
    disp(yyyymmdd);    
    
    load([inputFolder,'\','ESA_CCI_SM_',yyyymmdd,'.mat']);
    
    sm_all(:,:,k) = single(sm);        
    obstime_all(:,:,k) = single(obstime);        
    
    k = k+1;    
end

sm_crop = sm_all(row_start:row_end,col_start:col_end,:);
save_filename = 'SM_COA_daily.mat';
save(save_filename,'sm_crop','-v7.3');

obstime_crop_temp = obstime_all(row_start:row_end,col_start:col_end,:);
obstime_crop = single(NaN(size(obstime_crop_temp)));
for k = 1:size(obstime_crop,3)
    tic
    tempDS = NaN(3,3);
    for i = 1:size(obstime_crop,1)
        for j = 1:size(obstime_crop,2)
            
            temp_obstime = obstime_crop_temp(i,j,k);
            try
                tempDS(i,j) = addtodate(sinceDate,temp_obstime, 'day');
            catch
            end            
            
        end
    end
    toc
    
    try
    disp(datestr(nanmean(tempDS(:)), 'yyyy-mm-dd HH:MM:SS'))
    catch
    end
    
    obstime_crop(:,:,k) = tempDS;
    
end

save_filename = 'OBSTIME_COA_daily.mat';
save(save_filename,'obstime_crop','-v7.3');

%% AMSR-E case

% clear; close all; clc;
% 
% inputFolder='AMSR-E\D'; % input folder DSC
% 
% a = 41.00; b = 41.75; % Latitude boundary
% c = -5.75; d = -5.00; % Longitude boundary
% 
% row_start = (90-b)/0.25+1; row_end = (90-a)/0.25;
% col_start = (180+c)/0.25+1; col_end = (180+d)/0.25;
% 
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% % tc_crop = tc(row_start:row_end, col_start:col_end);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% % wf_crop = wf(row_start:row_end, col_start:col_end);
% 
% % To make the list of date from date to date
% from_year = 2009; to_year = 2011;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% % Start / end date of timeseries
% startDate = 20091201; startInd = find(startDate == date_list(:,1)); % Input Start Date
% endDate = 20101231; endInd = find(endDate == date_list(:,1)); % Input End Date
% 
% sm = single(NaN*ones(720,1440,endInd-startInd+1));
% lst_all = single(NaN*ones(720,1440,endInd-startInd+1));
% od6_all = single(NaN*ones(720,1440,endInd-startInd+1));
% tc_all = single(NaN*ones(720,1440,endInd-startInd+1));
% wf_all = single(NaN*ones(720,1440,endInd-startInd+1));
% k = 1;
% for i = startInd:endInd
%     yearmmdd = date_list(i,1); % Number
%     yyyymmdd=num2str(yearmmdd); % String
%     
%     disp(yyyymmdd);
%     
%     eval(['inputPath=''',inputFolder,'\','LPRM_AMSR-E_',yyyymmdd,...
%         '.mat',''';']);
%     
%     load(inputPath);
%     
%     tempsm = sm6;
%     tempsm(od6>0.8 | lst < 273.15 | tc>10 | wf>10) = NaN;
%     
%     sm(:,:,k) = single(tempsm);
%     lst_all(:,:,k) = single(lst);
%     od6_all(:,:,k) = single(od6);
%     tc_all(:,:,k) = single(tc);
%     wf_all(:,:,k) = single(wf);
%     
%     k = k+1;
%     
% end
% 
% warning('off','all')
% sm = smoothn(sm,10^-6, 'robust');
% 
% sm_crop = sm(row_start:row_end,col_start:col_end,:);
% lst_crop = lst_all(row_start:row_end,col_start:col_end,:);
% od6_crop = od6_all(row_start:row_end,col_start:col_end,:);
% tc_crop = tc_all(row_start:row_end,col_start:col_end,:);
% wf_crop = wf_all(row_start:row_end,col_start:col_end,:);
% 
% sm_crop(sm_crop<0 | lst_crop <273.15 | od6_crop >0.8 | tc_crop > 10 | wf_crop>10) = NaN;
% 
% save_filename = 'SM_COA_daily.mat';
% save(save_filename,'sm_crop','-v7.3');
% 
% save_filename = 'LST_COA_daily.mat';
% save(save_filename,'lst_crop','-v7.3');
% 
% save_filename = 'OD6_COA_daily.mat';
% save(save_filename,'od6_crop','-v7.3');