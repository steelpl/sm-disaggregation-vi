clear; close all; clc;

fullPath = 'MODIS_lst_MYD11A1.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_aqua = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath ='MODIS_lst_MOD11A1.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_terra = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start date of timeseries
startDate = 20120801; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20151231; % Input End Date
endInd = find(endDate == date_list(:,1));
date_list_selected = date_list(startInd:endInd,:);


load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
 
lst_means= single(NaN*ones(101,233,10));
for row = 1:101
    for col = 1:233
        if  tc(row, col) <= 10 &&...
                wf(row, col) <= 10 &&...
                coastline_map(row, col) == 1
            
            for dateIdx = 1:size(date_list_selected,1)
                
                means = [];
                stds = [];
                for no_neigh = 0:100
                    row_start = row - no_neigh; row_start(row_start<1) = 1;
                    row_end = row + no_neigh; row_end(row_end>101) = 101;
                    
                    col_start = col - no_neigh; col_start(col_start<1) = 1;
                    col_end = col + no_neigh; col_end(col_end>233) = 233;
                    
                    neighLST_aqua = lst_aqua(row_start:row_end,col_start:col_end,dateIdx);
                    tempMean_aqua = nanmean(neighLST_aqua(:));
                    tempStd_aqua = nanstd(neighLST_aqua(:));
                    
                    neighLST_terra = lst_terra(row_start:row_end,col_start:col_end,dateIdx);
                    tempMean_terra = nanmean(neighLST_terra(:));
                    tempStd_terra = nanstd(neighLST_terra(:));
                    
                    means = [means;tempMean_terra-tempMean_aqua];
                    stds = [stds;tempStd_aqua,tempStd_terra];
                end
                subplot(2,1,1)
                plot(means,'r-');
                xlim([0,100]); ylim([-5,10]);
                title('Mean differences')
                
                subplot(2,1,2)
                plot(stds(:,1))
                hold on
                plot(stds(:,2))
                hold off
                xlim([0,100]); ylim([0,6]);
                title('Standard dev.')
            end
        end
    end
end
            