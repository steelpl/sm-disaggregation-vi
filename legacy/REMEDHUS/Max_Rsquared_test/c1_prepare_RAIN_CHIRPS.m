% Scriped by : Seokhyeon Kim
% Date : 13-07-2015
% Matlab version : R2014b
% Object : Rainfall data preparation

clear; close all; clc;

% To make the list of date from date to date
date_list = FUN_GenDateList(2001, 2020);
startDate = 20100101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries

date_list_selected = date_list(startInd:endInd,:);

% REMEDHUS
a = 41.00; b = 41.75; % Latitude boundary
c = -5.75; d = -5.00; % Longitude boundary

r_start = (50-b)/0.25+1;r_end = (50-a)/0.25;
c_start = (c+180)/0.25+1;c_end = (d+180)/0.25;

RAIN_all = NaN(r_end-r_start+1,c_end-c_start+1,endInd-startInd+1);
for i = 1:size(date_list_selected,1)
    
    yyyymmdd = date_list_selected(i,1); % Number    
    yyyymmdd_str = num2str(yyyymmdd);
    disp(yyyymmdd_str);    
    
    input_file=['D:\01.Original\CHIRPS\',...
        'chirps-v2.0.',yyyymmdd_str(1,1:4),'.',yyyymmdd_str(1,5:6),'.',yyyymmdd_str(1,7:8),'.tif'];
    
    GRR_whole = GRIDobj(input_file);
    
    GRR_crop = GRR_whole.Z(r_start:r_end, c_start:c_end);        
    GRR_crop(GRR_crop==-9999) = NaN;
    
    imagesc(GRR_crop);
    
    RAIN_all(:,:,i) = GRR_crop;   
    
end

save_filename = 'P_CHIRPS_daily.mat';
save(save_filename,'RAIN_all','-v7.3');