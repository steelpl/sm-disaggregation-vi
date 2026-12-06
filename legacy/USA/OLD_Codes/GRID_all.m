%% a_TVDI_COA

clear; close all; clc

no_neigh = 1;
% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% TVDI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', []

% SM Type
STYP = []; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

% if strcmp(STYP,'_fill') == 1
    fullPath = 'ERA_st_fill.mat';
% else
%     fullPath = 'ERA_st.mat';
% end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = [VI, '_COA_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

deltaVI = 0.1;
VT = single(NaN*ones(101,233,30));
for row = 1:101
    tic
    for col = 1:233
        if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10
            
            row_start = row - no_neigh; row_start(row_start<1) = 1;
            row_end = row + no_neigh; row_end(row_end>101) = 101;
            
            col_start = col - no_neigh; col_start(col_start<1) = 1;
            col_end = col + no_neigh; col_end(col_end>233) = 233;            
                        
            vi_temp = vi_coarse(row_start:row_end,col_start:col_end,:); vi_temp = vi_temp(:);
            lst_temp = lst_all(row_start:row_end,col_start:col_end,:); lst_temp = lst_temp(:);
            
            % Linear regression for U/L boundary
            tempVT = [];
            for dvi = 0:deltaVI:1-deltaVI
                tempIdx = find(vi_temp >= dvi & vi_temp < (dvi+deltaVI));
                tempLst = lst_temp(tempIdx);
                
                if isempty(tempLst) == 1
                    minLst = NaN; maxLst = NaN;
                    
                else
                    minLst = min(tempLst); maxLst = max(tempLst);
                    
                end
                
                tempVT = [tempVT; dvi, dvi+deltaVI, minLst, maxLst];
                
            end
            
            vi = (tempVT(:,1)+tempVT(:,2))/2;
            minLST = tempVT(:,3); 
            maxLST = tempVT(:,4);             
            
            VT(row, col, :) = [vi;minLST;maxLST];           
            
        end
    end
    toc
end

save_filename = ['VmaxTminT_',VI,VTYP,endName];
save(save_filename,'VT','-v7.3');

% Calculate coarse TVDI
load(['VmaxTminT_',VI,VTYP,endName]);
tvdi = single(NaN*ones(101,233,1248));
for dateIdx = 1:size(vi_coarse,3)
    tic
    disp([num2str(dateIdx),' / ', num2str(size(vi_coarse,3))]);
    for row  = 1:101
        for col = 1:233
            
            tempVi = vi_coarse(row,col,dateIdx);
            tempLst = lst_all(row,col,dateIdx);            
            
            tempVT = VT(row,col,:); tempVT = tempVT(:); tempVT = reshape(tempVT,[],3);
            [any_nan_rows, ~] = find(isnan(tempVT));
            tempVT(any_nan_rows,:) = [];
            
            if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                    tc(row, col) < 10 && wf(row, col) < 10 &&...
                    isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1 && size(tempVT,1) >=2
                
                vi = tempVT(:,1); minLST = tempVT(:,2); maxLST = tempVT(:,3);
                minTemp = interp1(vi,minLST,tempVi,'linear','extrap');
                maxTemp = interp1(vi,maxLST,tempVi,'linear','extrap');
                
                tempValue = (tempLst - minTemp)/(maxTemp - minTemp);
                
                tvdi(row,col,dateIdx) = tempValue;
                
            end
        end
    end
    toc
end

tvdi(tvdi>1) = 1; tvdi(tvdi<0) = 0;
 
save_filename = ['TVDI_',VI,VTYP,'_COA',endName];
save(save_filename,'tvdi','-v7.3'); 




clear; close all; clc

no_neigh = 1;
% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% TVDI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', []

% SM Type
STYP = '_fill'; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

% if strcmp(STYP,'_fill') == 1
    fullPath = 'ERA_st_fill.mat';
% else
%     fullPath = 'ERA_st.mat';
% end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = [VI, '_COA_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

deltaVI = 0.1;
VT = single(NaN*ones(101,233,30));
for row = 1:101
    tic
    for col = 1:233
        if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10
            
            row_start = row - no_neigh; row_start(row_start<1) = 1;
            row_end = row + no_neigh; row_end(row_end>101) = 101;
            
            col_start = col - no_neigh; col_start(col_start<1) = 1;
            col_end = col + no_neigh; col_end(col_end>233) = 233;            
                        
            vi_temp = vi_coarse(row_start:row_end,col_start:col_end,:); vi_temp = vi_temp(:);
            lst_temp = lst_all(row_start:row_end,col_start:col_end,:); lst_temp = lst_temp(:);
            
            % Linear regression for U/L boundary
            tempVT = [];
            for dvi = 0:deltaVI:1-deltaVI
                tempIdx = find(vi_temp >= dvi & vi_temp < (dvi+deltaVI));
                tempLst = lst_temp(tempIdx);
                
                if isempty(tempLst) == 1
                    minLst = NaN; maxLst = NaN;
                    
                else
                    minLst = min(tempLst); maxLst = max(tempLst);
                    
                end
                
                tempVT = [tempVT; dvi, dvi+deltaVI, minLst, maxLst];
                
            end
            
            vi = (tempVT(:,1)+tempVT(:,2))/2;
            minLST = tempVT(:,3); 
            maxLST = tempVT(:,4);             
            
            VT(row, col, :) = [vi;minLST;maxLST];           
            
        end
    end
    toc
end

save_filename = ['VmaxTminT_',VI,VTYP,endName];
save(save_filename,'VT','-v7.3');

% Calculate coarse TVDI
load(['VmaxTminT_',VI,VTYP,endName]);
tvdi = single(NaN*ones(101,233,1248));
for dateIdx = 1:size(vi_coarse,3)
    tic
    disp([num2str(dateIdx),' / ', num2str(size(vi_coarse,3))]);
    for row  = 1:101
        for col = 1:233
            
            tempVi = vi_coarse(row,col,dateIdx);
            tempLst = lst_all(row,col,dateIdx);            
            
            tempVT = VT(row,col,:); tempVT = tempVT(:); tempVT = reshape(tempVT,[],3);
            [any_nan_rows, ~] = find(isnan(tempVT));
            tempVT(any_nan_rows,:) = [];
            
            if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                    tc(row, col) < 10 && wf(row, col) < 10 &&...
                    isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1 && size(tempVT,1) >=2
                
                vi = tempVT(:,1); minLST = tempVT(:,2); maxLST = tempVT(:,3);
                minTemp = interp1(vi,minLST,tempVi,'linear','extrap');
                maxTemp = interp1(vi,maxLST,tempVi,'linear','extrap');
                
                tempValue = (tempLst - minTemp)/(maxTemp - minTemp);
                
                tvdi(row,col,dateIdx) = tempValue;
                
            end
        end
    end
    toc
end

tvdi(tvdi>1) = 1; tvdi(tvdi<0) = 0;
 
save_filename = ['TVDI_',VI,VTYP,'_COA',endName];
save(save_filename,'tvdi','-v7.3'); 

%% a_R_window

clear; close all; clc;

outputFolder = 'Results_datasets';
minObs = 100; % minimum number of observations to calculate correlation coefficients
maxWsize = 150;

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% (3) TVDI
VTYP = '_GRID'; % '_GRID', '_ALL', '_CC', '_INT', [];

% (4) SM Type
STYP = []; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

if strcmp(STYP,'_fill') == 1
    fullPath = [SM, '_raw_fill.mat'];
else
    fullPath = [SM, '_raw.mat'];
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_rs = ',var_name,';']); eval(['clear ',var_name,';']);

if isempty(VTYP) ~= 1
    fullPath = ['TVDI_',VI,VTYP,'_COA',endName];
    
else 
    fullPath = [VI,'_COA_daily',endName];
    
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

R_all = single(NaN*ones(101,233,maxWsize));
for window_size = 1:maxWsize
    tic
    for row = 1:101
        for col = 1:233
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10
            
                rawData = sm_rs(row,col,:);rawData = rawData(:);
                avgData = nanmoving_average(rawData,window_size,1);
                avgData = avgData(startInd_pro:endInd_pro,1);
                viData = vi(row,col,startInd_pro:endInd_pro);viData=viData(:);
                
                noObs = ~isnan(avgData); noObs = sum(noObs);                
                if noObs >= minObs                    
                    [R,~] = corrcoef(avgData,viData,'rows','pairwise');
                    R_all(row,col,window_size) = R(2,1);                    
                end                
            end
        end
    end
    toc
end

if isempty(VTYP) ~= 1
    save_filename = [outputFolder,'\R_',SM,'_',VI,'_TVDI',VTYP,endName];
    
else
    save_filename = [outputFolder,'\R_',SM,'_',VI,endName];

end
save(save_filename,'R_all','-v7.3');


clear; close all; clc;

outputFolder = 'Results_datasets';
minObs = 100; % minimum number of observations to calculate correlation coefficients
maxWsize = 150;

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% (3) TVDI
VTYP = '_GRID'; % '_GRID', '_ALL', '_CC', '_INT', [];

% (4) SM Type
STYP = '_fill'; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

if strcmp(STYP,'_fill') == 1
    fullPath = [SM, '_raw_fill.mat'];
else
    fullPath = [SM, '_raw.mat'];
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_rs = ',var_name,';']); eval(['clear ',var_name,';']);

if isempty(VTYP) ~= 1
    fullPath = ['TVDI_',VI,VTYP,'_COA',endName];
    
else 
    fullPath = [VI,'_COA_daily',endName];
    
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

R_all = single(NaN*ones(101,233,maxWsize));
for window_size = 1:maxWsize
    tic
    for row = 1:101
        for col = 1:233
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10
            
                rawData = sm_rs(row,col,:);rawData = rawData(:);
                avgData = nanmoving_average(rawData,window_size,1);
                avgData = avgData(startInd_pro:endInd_pro,1);
                viData = vi(row,col,startInd_pro:endInd_pro);viData=viData(:);
                
                noObs = ~isnan(avgData); noObs = sum(noObs);                
                if noObs >= minObs                    
                    [R,~] = corrcoef(avgData,viData,'rows','pairwise');
                    R_all(row,col,window_size) = R(2,1);                    
                end                
            end
        end
    end
    toc
end

if isempty(VTYP) ~= 1
    save_filename = [outputFolder,'\R_',SM,'_',VI,'_TVDI',VTYP,endName];
    
else
    save_filename = [outputFolder,'\R_',SM,'_',VI,endName];

end
save(save_filename,'R_all','-v7.3');


%% a_smooth_RnK

clear; close all; clc;

outputFolder = 'Results_datasets';

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% TVDI
VTYP = '_GRID'; % '_GRID', '_ALL', '_CC', '_INT', [];

% SM Type
STYP = []; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% k type
kconst = 60;
KTYP = ['_const',num2str(kconst)]; % '_absmax', '_max', ['_const',num2str(kconst)]

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

if strcmp(KTYP,['_const',num2str(kconst)]) == 1
    K = single(kconst*ones(101,233));
    K(coastline_map ~= 1 | tc >= 10 | wf >= 10) = NaN;
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\K_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
    else
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
    end
    save(save_filename,'K','-v7.3');
    
    
    if isempty(VTYP) ~= 1
        load([outputFolder,'/','R_',SM,'_',VI,'_TVDI',VTYP,endName]);
    else
        load([outputFolder,'/','R_',SM,'_',VI,endName]);
    end
    
    % To make the list of date from date to date
    date_list = FUN_GenDateList(2010, 2020);
    
    startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    
    startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
    endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing
    
    R_smooth = single(NaN*ones(size(R_all)));    
    for row = 1:101
        tic
        for col = 1:233
            
            tempR = R_all(row, col, :); tempR = tempR(:);
            no_non_nans = ~isnan(tempR); no_non_nans = sum(no_non_nans);
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                    no_non_nans ~= 0 && tc(row, col) < 10 && wf(row, col) < 10
                
                smoothR = smooth(tempR,0.2,'rloess');
                R_smooth(row,col,:) = smoothR;                
                
            end
        end % loop over col
        toc
    end % loop row    
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_TVDI',VTYP,'_smooth',endName];
        save(save_filename,'R_smooth','-v7.3');        
        
    else        
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
        save(save_filename,'K','-v7.3');
        
    end   
    
else
    
    if isempty(VTYP) ~= 1
        load([outputFolder,'/','R_',SM,'_',VI,'_TVDI',VTYP,endName]);
    else
        load([outputFolder,'/','R_',SM,'_',VI,endName]);
    end
    
    % To make the list of date from date to date
    date_list = FUN_GenDateList(2010, 2020);
    
    startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    
    startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
    endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing    
    
    R_smooth = single(NaN*ones(size(R_all)));
    K = single(NaN*ones(101,233));
    for row = 1:101
        tic
        for col = 1:233
            
            tempR = R_all(row, col, :); tempR = tempR(:);
            no_non_nans = ~isnan(tempR); no_non_nans = sum(no_non_nans);
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                    no_non_nans ~= 0 && tc(row, col) < 10 && wf(row, col) < 10
                
                smoothR = smooth(tempR,0.2,'rloess');
                R_smooth(row,col,:) = smoothR;
                
                if strcmp(KTYP,'_absmax') == 1
                    
                    [ps, vs] = findinflections(0, smoothR);
                    temppvs = [[ps;vs],[abs(smoothR(ps));abs(smoothR(vs))]];
                    [~,maxIdx] = max(temppvs(:,2));
                    
                    if isempty(maxIdx) ~= 1
                        K(row,col) = temppvs(maxIdx,1);
                    else
                        K(row,col) = 9999;
                    end
                    
                elseif strcmp(KTYP,'_max') == 1
                    [tempMax, k] = max(smoothR);
                    
                    if isnan(tempMax) ~= 1
                        K(row,col) = k;
                    else
                        K(row,col) = 9999;
                    end                    
                end
            end
        end % loop over col
        toc
    end % loop row
    
    tempKmean = K(:); tempKmean(tempKmean == 9999) = NaN;
    tempKmean = nanmean(tempKmean);
    
    K(K == 9999) = round(tempKmean);
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_TVDI',VTYP,'_smooth',endName];
        save(save_filename,'R_smooth','-v7.3');
        
        save_filename = [outputFolder,'\K_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
        save(save_filename,'K','-v7.3');
        
    else
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_smooth',endName];
        save(save_filename,'R_smooth','-v7.3');
        
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
        save(save_filename,'K','-v7.3');
    end
    
end



clear; close all; clc;

outputFolder = 'Results_datasets';

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% TVDI
VTYP = '_GRID'; % '_GRID', '_ALL', '_CC', '_INT', [];

% SM Type
STYP = '_fill'; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% k type
kconst = 60;
KTYP = ['_const',num2str(kconst)]; % '_absmax', '_max', ['_const',num2str(kconst)]

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

if strcmp(KTYP,['_const',num2str(kconst)]) == 1
    K = single(kconst*ones(101,233));
    K(coastline_map ~= 1 | tc >= 10 | wf >= 10) = NaN;
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\K_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
    else
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
    end
    save(save_filename,'K','-v7.3');
    
    
    if isempty(VTYP) ~= 1
        load([outputFolder,'/','R_',SM,'_',VI,'_TVDI',VTYP,endName]);
    else
        load([outputFolder,'/','R_',SM,'_',VI,endName]);
    end
    
    % To make the list of date from date to date
    date_list = FUN_GenDateList(2010, 2020);
    
    startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    
    startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
    endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing
    
    R_smooth = single(NaN*ones(size(R_all)));    
    for row = 1:101
        tic
        for col = 1:233
            
            tempR = R_all(row, col, :); tempR = tempR(:);
            no_non_nans = ~isnan(tempR); no_non_nans = sum(no_non_nans);
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                    no_non_nans ~= 0 && tc(row, col) < 10 && wf(row, col) < 10
                
                smoothR = smooth(tempR,0.2,'rloess');
                R_smooth(row,col,:) = smoothR;                
                
            end
        end % loop over col
        toc
    end % loop row    
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_TVDI',VTYP,'_smooth',endName];
        save(save_filename,'R_smooth','-v7.3');        
        
    else        
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
        save(save_filename,'K','-v7.3');
        
    end   
    
else
    
    if isempty(VTYP) ~= 1
        load([outputFolder,'/','R_',SM,'_',VI,'_TVDI',VTYP,endName]);
    else
        load([outputFolder,'/','R_',SM,'_',VI,endName]);
    end
    
    % To make the list of date from date to date
    date_list = FUN_GenDateList(2010, 2020);
    
    startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    
    startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
    endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing    
    
    R_smooth = single(NaN*ones(size(R_all)));
    K = single(NaN*ones(101,233));
    for row = 1:101
        tic
        for col = 1:233
            
            tempR = R_all(row, col, :); tempR = tempR(:);
            no_non_nans = ~isnan(tempR); no_non_nans = sum(no_non_nans);
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                    no_non_nans ~= 0 && tc(row, col) < 10 && wf(row, col) < 10
                
                smoothR = smooth(tempR,0.2,'rloess');
                R_smooth(row,col,:) = smoothR;
                
                if strcmp(KTYP,'_absmax') == 1
                    
                    [ps, vs] = findinflections(0, smoothR);
                    temppvs = [[ps;vs],[abs(smoothR(ps));abs(smoothR(vs))]];
                    [~,maxIdx] = max(temppvs(:,2));
                    
                    if isempty(maxIdx) ~= 1
                        K(row,col) = temppvs(maxIdx,1);
                    else
                        K(row,col) = 9999;
                    end
                    
                elseif strcmp(KTYP,'_max') == 1
                    [tempMax, k] = max(smoothR);
                    
                    if isnan(tempMax) ~= 1
                        K(row,col) = k;
                    else
                        K(row,col) = 9999;
                    end                    
                end
            end
        end % loop over col
        toc
    end % loop row
    
    tempKmean = K(:); tempKmean(tempKmean == 9999) = NaN;
    tempKmean = nanmean(tempKmean);
    
    K(K == 9999) = round(tempKmean);
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_TVDI',VTYP,'_smooth',endName];
        save(save_filename,'R_smooth','-v7.3');
        
        save_filename = [outputFolder,'\K_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
        save(save_filename,'K','-v7.3');
        
    else
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_smooth',endName];
        save(save_filename,'R_smooth','-v7.3');
        
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
        save(save_filename,'K','-v7.3');
    end
    
end


%% a_LP

clear; close all; clc;

outputFolder = 'Results_datasets';

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% (3) TVDI
VTYP = '_GRID'; % '_GRID', '_ALL', '_CC', '_INT', [];

% (4) SM Type
STYP = []; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% k type
kconst = 60;
KTYP = ['_const',num2str(kconst)]; % '_absmax', '_max', ['_const',num2str(kconst)]

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

if isempty(VTYP) ~= 1
    fullPath = [outputFolder,'\K_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
else
    fullPath = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['k = ',var_name,';']); eval(['clear ',var_name,';']);

if strcmp(STYP,'_fill') == 1
    fullPath = [SM, '_raw_fill.mat'];
else
    fullPath = [SM, '_raw.mat'];
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

if isempty(VTYP) ~= 1
    fullPath = ['TVDI_',VI,VTYP,'_COA.mat'];
    
else 
    fullPath = [VI,'_COA_daily.mat'];
    
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

LP = single(NaN*ones(101,233,endInd_pro-startInd_pro+1));
for dateIdx = startInd_pro:endInd_pro
    tic
    for row = 1:101
        for col = 1:233
            if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                    isnan(k(row, col)) ~= 1 && tc(row, col) < 10 && wf(row, col) < 10
                
                sm = sm_coarse(row, col, dateIdx-k(row, col)+1:dateIdx); sm = sm(:);
                tempVI = vi(row, col,:); tempVI = tempVI(:);
                
                LP(row,col,dateIdx) = nanmean(sm)/tempVI(dateIdx,1);
                
            end
        end % loop over col
    end % loop row
    toc
end % loop over days

LP(:,:,1:startInd_pro-1) = [];

if isempty(VTYP) ~= 1
    save_filename = [outputFolder,'\LP_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
else
    save_filename = [outputFolder,'\LP_',SM,'_',VI,KTYP,endName];
end
save(save_filename,'LP','-v7.3');



clear; close all; clc;

outputFolder = 'Results_datasets';

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% (3) TVDI
VTYP = '_GRID'; % '_GRID', '_ALL', '_CC', '_INT', [];

% (4) SM Type
STYP = '_fill'; % '_fill';

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

% k type
kconst = 60;
KTYP = ['_const',num2str(kconst)]; % '_absmax', '_max', ['_const',num2str(kconst)]

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

if isempty(VTYP) ~= 1
    fullPath = [outputFolder,'\K_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
else
    fullPath = [outputFolder,'\K_',SM,'_',VI,KTYP,endName];
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['k = ',var_name,';']); eval(['clear ',var_name,';']);

if strcmp(STYP,'_fill') == 1
    fullPath = [SM, '_raw_fill.mat'];
else
    fullPath = [SM, '_raw.mat'];
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

if isempty(VTYP) ~= 1
    fullPath = ['TVDI_',VI,VTYP,'_COA.mat'];
    
else 
    fullPath = [VI,'_COA_daily.mat'];
    
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

LP = single(NaN*ones(101,233,endInd_pro-startInd_pro+1));
for dateIdx = startInd_pro:endInd_pro
    tic
    for row = 1:101
        for col = 1:233
            if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                    isnan(k(row, col)) ~= 1 && tc(row, col) < 10 && wf(row, col) < 10
                
                sm = sm_coarse(row, col, dateIdx-k(row, col)+1:dateIdx); sm = sm(:);
                tempVI = vi(row, col,:); tempVI = tempVI(:);
                
                LP(row,col,dateIdx) = nanmean(sm)/tempVI(dateIdx,1);
                
            end
        end % loop over col
    end % loop row
    toc
end % loop over days

LP(:,:,1:startInd_pro-1) = [];

if isempty(VTYP) ~= 1
    save_filename = [outputFolder,'\LP_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName];
else
    save_filename = [outputFolder,'\LP_',SM,'_',VI,KTYP,endName];
end
save(save_filename,'LP','-v7.3');

%% b_interpo_FM_TVDI

clear; close all; clc;

no_workers = 4; % Number of workers for implementing 'parfor'

% Spatial resolution
RES = 'MED'; % 'FINE' (250 m) or 'MED' (10 km)

% MODIS VI to be interploated
VI = 'NDVI'; % 'NDVI' or 'EVI'

% VTCI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', '_INT', []

% SM Type
STYP = []; % '_fill';

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

[CC, ~] = geotiffread('wcs_25.tiff'); CC = double(CC(163:263,221:453));
CC(CC == 0) = NaN;

A = 1:3; % 1 : tropical
B = 4:7; % 2 : arid
C = 8:16; % 3 : temperate
D = 17:32; % 4 : cold & 5: polar
% D = 17:28; % 4 : cold
% E = 29:30;% 5 : polar

CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
% CC(ismember(CC, E)) = 105;

CC = CC - 100; CC(CC < 0) = NaN; CC_vector = CC(:);
CC_fill = round(smoothn(CC)); 

% if strcmp(STYP,'_fill') == 1
    fullPath = 'ERA_st_fill.mat';
% else
%     fullPath = 'ERA_st.mat';
% end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);

inputFolder=[VI,'_',RES,'_daily']; % output folder

outputFolder=[VI,'_TVDI',VTYP,'_',RES,'_daily',STYP]; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

fullList = dir(inputFolder);
no_cases = length(fullList);
non_completed = {};
for i=3:no_cases    
    if  ismember(fullList(i).name,completed_fileList) == 0
        non_completed =...
            [non_completed; cellstr(fullList(i).name)];
    end
end

parpool('local',no_workers);
no_cases = length(non_completed);
parfor i = 1:no_cases
    
    fun_interpo_FM_TVDI(i, non_completed,...
        lst_all,RES,VI,VTYP,STYP,CC_fill,...
        inputFolder,outputFolder)
    
end



clear; close all; clc;

no_workers = 4; % Number of workers for implementing 'parfor'

% Spatial resolution
RES = 'MED'; % 'FINE' (250 m) or 'MED' (10 km)

% MODIS VI to be interploated
VI = 'NDVI'; % 'NDVI' or 'EVI'

% VTCI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', '_INT', []

% SM Type
STYP = '_fill'; % '_fill';

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

[CC, ~] = geotiffread('wcs_25.tiff'); CC = double(CC(163:263,221:453));
CC(CC == 0) = NaN;

A = 1:3; % 1 : tropical
B = 4:7; % 2 : arid
C = 8:16; % 3 : temperate
D = 17:32; % 4 : cold & 5: polar
% D = 17:28; % 4 : cold
% E = 29:30;% 5 : polar

CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
% CC(ismember(CC, E)) = 105;

CC = CC - 100; CC(CC < 0) = NaN; CC_vector = CC(:);
CC_fill = round(smoothn(CC)); 

% if strcmp(STYP,'_fill') == 1
    fullPath = 'ERA_st_fill.mat';
% else
%     fullPath = 'ERA_st.mat';
% end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);

inputFolder=[VI,'_',RES,'_daily']; % output folder

outputFolder=[VI,'_TVDI',VTYP,'_',RES,'_daily',STYP]; % output folder
mkdir(['',outputFolder,'']) % make the output folder

finishList = dir(outputFolder);
no_cases = length(finishList);
completed_fileList = cell(no_cases-2,1); % full list
for i=3:no_cases
    completed_fileList(i-2,1) = cellstr(finishList(i).name);
    
end

fullList = dir(inputFolder);
no_cases = length(fullList);
non_completed = {};
for i=3:no_cases    
    if  ismember(fullList(i).name,completed_fileList) == 0
        non_completed =...
            [non_completed; cellstr(fullList(i).name)];
    end
end

% parpool('local',no_workers);
no_cases = length(non_completed);
parfor i = 1:no_cases
    
    fun_interpo_FM_TVDI(i, non_completed,...
        lst_all,RES,VI,VTYP,STYP,CC_fill,...
        inputFolder,outputFolder)
    
end




