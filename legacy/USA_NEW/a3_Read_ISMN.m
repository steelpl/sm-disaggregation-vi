% Scriped by : Seokhyeon Kim
% Date : 23-09-2014
% Matlab version : R2013b
% Objectives : Read Global in-situ data from ISMN and save each data in a file

clear; close all; clc;

minObs = 100; % minimum overlap period to be considered
wSize = 0.25; % one-side size in datenumber
                      % e.g. 0.25 = 6 hours => both: 6x2 = 12 hours
                      % e.g. 0.125 = 3 hours => both: 3x2 = 6 hours
                      % e.g. 0.0625 = 1.5 hours => both: 1.5x2 = 3 hours

cellSize_coa = 0.25; cellSize_med = 0.05; cellSize_fine = 0.01;

a = 24.25; b = 49.50; % Latitude boundary
c = -125.00; d = -66.75; % Longitude boundary

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
load('coastline_map')
load('SM_COA_daily.mat')

inputFolder='GR_SM_GLOBAL'; % input folder in-situ SM
outputFolder='INSU_SM'; % output folder
mkdir(['',outputFolder,'']) % make the output folder

% To make the list of date from date to date
date_list = FUN_GenDateList(2001, 2020);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startStudy = 20100101; startStudyInd = find(startStudy == date_list(:,1)); % Start date of data
endStudy = 20111231; endStudyInd = find(endStudy == date_list(:,1));% End date of data
startIDX = find(startStudy == date_list_selected(:,1));

load('OBSTIME_COA_daily.mat')
obstime_crop_mean = nanmean(obstime_crop,3);

% Get information of input folder
networkList = dir(inputFolder);
networkNames = struct2cell(networkList)';
networkNames = char(networkNames(3:end,1));

no_networks = size(networkList,1)-2;
inform_stn_all = {};
for NetworkIDX = 6%1:no_networks
    tic
    folder_network = [inputFolder,'/',networkList(NetworkIDX+2).name];
    stationList = dir(folder_network);
    no_stations = size(stationList,1) - 2;
    
    for StationIDX = 57%1:no_stations                
        folder_station =[folder_network,'/',stationList(StationIDX+2).name];
        
        % Reading station soil property
        fileFilter = [folder_station,'/','*_','static','_*.csv'];
        fileStruct = dir(fileFilter);
        
        if isempty(fileStruct) == 0
            checkFileName = struct2cell(fileStruct)';
            checkFileName = char(checkFileName(1,1));
            
            fullFilename = [folder_station,'/',checkFileName];
            fileID = fopen(fullFilename,'r');
            
            formatSpec = '%*s %*s %*s %*f %f %f';
            Details_soil = textscan(fileID, formatSpec,...
                'HeaderLines',8,'Delimiter', ',','MultipleDelimsAsOne',1);            
            fclose(fileID);
            try                
                soilProperty = [Details_soil{1, 1}(1:5,1),Details_soil{1, 2}(1:5,1)];
                
            catch
                soilProperty = [];
                
            end
            
        else
            soilProperty = [];
            
        end
        
        % Surface soil moisture        
        fileFilter_sm = [folder_station,'/','*_','sm','_*.stm'];
        fileStruct_sm = dir(fileFilter_sm);
        
        % Land surface temperature
        fileFilter_ts = [folder_station,'/','*_','ts','_*.stm'];
        fileStruct_ts = dir(fileFilter_ts);
        
        if isempty(fileStruct_sm) == 0 
            formatSpec = '%s %s %s %s %f %f %s %u %s';
            
            checkFileName = struct2cell(fileStruct_sm)';
            checkFileName = char(checkFileName(1,1));            
            Details_sm = textscan(checkFileName, formatSpec,...
                'Delimiter', '_');
            name_net = char(Details_sm{1,1});
            shortName_stn = char(Details_sm{1,3});
            meaDepth_sm = Details_sm{1, 6};
            
            meaDepth_ts = [];
            checkFileName = struct2cell(fileStruct_ts)';
            if isempty(checkFileName) ~= 1
                checkFileName = char(checkFileName(1,1));
                Details_ts = textscan(checkFileName, formatSpec,...
                    'Delimiter', '_');
                meaDepth_ts = Details_ts{1, 6};
                
            end
            
            if meaDepth_sm <= 0.1 % Measurement depth is less than 10 cm
                fileFilter_sm = [folder_station,'/','*_','sm','_*',num2str(meaDepth_sm),'*.stm'];
                fileStruct_sm = dir(fileFilter_sm);
                fileNames_sm = struct2cell(fileStruct_sm)';
                fileNames_sm = fileNames_sm(:,1);                
                
                fileNames_ts = [];
                if meaDepth_ts <= 0.1
                    fileFilter_ts = [folder_station,'/','*_','ts','_*',num2str(meaDepth_ts),'*.stm'];
                    fileStruct_ts = dir(fileFilter_ts);
                    fileNames_ts = struct2cell(fileStruct_ts)';
                    fileNames_ts = fileNames_ts(:,1);
                    
                end
                
                [m, n] = size(fileNames_sm);                
                for k = 1:m
                    
                    fileName_sm = fileNames_sm{k,1};
                    fullFilename_sm = [folder_station,'/',fileName_sm];
                    fileID = fopen(fullFilename_sm,'r');
                    
                    endRow = 1;
                    formatSpec = '%*s %*s %*s %*s %*s %*s %s %f %f %f %*f %*f %*f';
                    Details_sm = textscan(fileID, formatSpec,...
                        endRow, 'Delimiter', ' ','MultipleDelimsAsOne',1);
                    
                    if k == 1
                        name_stn = [name_net,'_',shortName_stn];
                        
                    elseif k > 1
                        name_stn = [name_net,'_',shortName_stn,'_',num2str(k-1)];
                        
                    end
                    
                    lat_stn = num2cell(Details_sm{:, 2});
                    lon_stn = num2cell(Details_sm{:, 3});
                    ele_stn = num2cell(Details_sm{:, 4});
                    
                    row_global_coa = ceil(((90-lat_stn{1, 1})/cellSize_coa)); 
                    col_global_coa = ceil(((180+lon_stn{1, 1})/cellSize_coa));                    
                    tc_stn = tc(row_global_coa, col_global_coa); 
                    wf_stn = wf(row_global_coa, col_global_coa);
                    coastline_stn = coastline_map(row_global_coa, col_global_coa);
                    
                    % Local matrix indices
                    row_local_coa = ceil((b - lat_stn{1, 1})/cellSize_coa);
                    row_local_med = ceil((b - lat_stn{1, 1})/cellSize_med);
                    row_local_fine = ceil((b - lat_stn{1, 1})/cellSize_fine);
                    
                    col_local_coa = ceil((lon_stn{1, 1} - c)/cellSize_coa);
                    col_local_med = ceil((lon_stn{1, 1} - c)/cellSize_med);
                    col_local_fine = ceil((lon_stn{1, 1} - c)/cellSize_fine);
                    
                    details_stn=[name_stn,lat_stn,lon_stn,ele_stn, meaDepth_sm];
                    inform_stn=[name_net, name_stn,lat_stn,lon_stn,ele_stn, meaDepth_sm,...
                        row_local_coa,col_local_coa,row_local_med,col_local_med,row_local_fine,col_local_fine];                    
                    fclose(fileID);
                    
                    fileID = fopen(fullFilename_sm,'r');
                    formatSpec = '%s %s %*s %*s %*s %*s %*s %*f %*f %*f %*f %*f %f %s %s %*[^\r]';
                    sm_stn = textscan(fileID, formatSpec,...
                        'Delimiter', ' ','MultipleDelimsAsOne',1);
                    fclose(fileID);
                    
                    noData_sm = length(sm_stn{1,1});
                    % non-flagged data
                    QC = zeros(noData_sm,1);
                    goodQuality = strmatch('G', char(sm_stn{1, 4}));
                    QC(goodQuality) = 1;
                    sm_stn{1, 3} (QC == 0) = NaN;
                    
                    % Soil moisture
                    noNonNans = sum(~isnan(sm_stn{1, 3}));                    
                    insitu_data_avail = 0;
                    if noNonNans > minObs                        
                        TIME_sm = [];
                        for jj=1:noData_sm
                            DateString = char([sm_stn{1, 1}{jj, 1},' ',sm_stn{1, 2}{jj, 1}]);                            
                            TIME_sm = [TIME_sm; datenum(DateString,'yyyy/mm/dd HH:MM')];
                            
                        end
                        
                        startIdx_insitu = datestr(TIME_sm(1,1),'yyyymmdd HH:MM:SS');
                        startIdx_insitu = str2num(startIdx_insitu(1,1:8));
                        startIdx_insitu = find (startIdx_insitu == date_list(:,1));
                        
                        endIdx_insitu = datestr(TIME_sm(end,1),'yyyymmdd HH:MM:SS');
                        endIdx_insitu = str2num(endIdx_insitu(1,1:8));
                        endIdx_insitu = find (endIdx_insitu == date_list(:,1));
                        
                        if startStudyInd >= startIdx_insitu && endStudyInd <= endIdx_insitu
                            startIdx = startStudyInd; endIdx = endStudyInd;
                            insitu_data_avail = 1;
                            
                        elseif startStudyInd >= startIdx_insitu && endStudyInd > endIdx_insitu
                            startIdx = startStudyInd; endIdx = endIdx_insitu;
                            insitu_data_avail = 1;
                            
                        elseif startStudyInd < startIdx_insitu && endStudyInd <= endIdx_insitu
                            startIdx = startIdx_insitu; endIdx = endStudyInd;
                            insitu_data_avail = 1;
                            
                        elseif startStudyInd < startIdx_insitu && endStudyInd > endIdx_insitu
                            startIdx = startIdx_insitu; endIdx = endIdx_insitu;
                            insitu_data_avail = 1;
                            
                        elseif startStudyInd >= endIdx_insitu || endStudyInd <= startIdx_insitu
                            startIdx = startStudyInd; endIdx = endStudyInd;
                            insitu_data_avail = 0;
                            
                        end
                        
                        % Filtering from 'topographic complexity' and 'wetland fraction'
                        if tc_stn > 10 || wf_stn > 10 || coastline_stn ~=1; insitu_data_avail = 0; end
                        
                    end
                    
                    % Date number at the grid cell
                    if isnan(obstime_crop_mean(row_local_coa,col_local_coa)) == 1
                        insitu_data_avail = 0;
                        
                    else                        
                        dateNum = obstime_crop(row_local_coa,col_local_coa,:);
                        dateNum = dateNum(:);
                        
                        try
                            nanx = isnan(dateNum);
                            t = 1:numel(dateNum);
                            dateNum(nanx) = interp1(t(~nanx), dateNum(~nanx), t(nanx));
                            
                            dateNum(1:startIDX-1,:) = [];
                            
                            if isnan(dateNum(end,1)) == 1
                                dateNum(end,1) = dateNum(end-1,1) + 1;
                                
                            end
                            
                        catch
                            insitu_data_avail = 0;
                            
                        end
                        
                    end
                    % =====================================
                    
                    if insitu_data_avail == 1        
                        
                        insituSM_daily =NaN(size(dateNum,1),1);
                        for  ii = 1:size(dateNum,1)
                            tempDN = dateNum(ii,1);
                            temp_abs = abs(tempDN - TIME_sm);
                            neighIdx = find(temp_abs <= wSize);

                            insituSM_daily(ii,1) = nanmean(sm_stn{1, 3}(neighIdx,1));
                            
                        end
                    end
                    
                    coarseSM = sm_crop(row_local_coa, col_local_coa,:);
                    coarseSM = coarseSM(:);
                    coarseSM(1:startIDX-1,:) = [];
                    
                    SM_all = [coarseSM, insituSM_daily];
                    
                    [any_nan_rows, ~] = find(isnan(SM_all));
                    SM_all(any_nan_rows,:) = [];
                    
                    noNonNans = size(SM_all,1);
                    if noNonNans >= minObs                        
                        
                        if isempty(fileNames_ts) ~= 1
                            
                            try
                                fileName_ts = fileNames_ts{k,1};
                                fullFilename_ts =[folder_station,'/',fileName_ts];
                                fileID = fopen(fullFilename_ts,'r');
                                
                                formatSpec = '%s %s %*s %*s %*s %*s %*s %*f %*f %*f %*f %*f %f %s %s %*[^\r]';
                                ts_stn = textscan(fileID, formatSpec,...
                                    'Delimiter', ' ','MultipleDelimsAsOne',1);
                                fclose(fileID);
                                noData_ts = length(ts_stn{1,1});
                                % non-flagged data
                                QC = zeros(noData_ts,1);
                                goodQuality = strmatch('G', char(ts_stn{1, 4}));
                                QC(goodQuality) = 1;
                                ts_stn{1, 3} (QC == 0) = NaN;
                                
                                % Land surface temperature
                                noNonNans = sum(~isnan(ts_stn{1, 3}));
                                insitu_data_avail = 0;
                                if noNonNans > minObs
                                    TIME_ts = [];
                                    for jj=1:noData_sm
                                        DateString = char([ts_stn{1, 1}{jj, 1},' ',ts_stn{1, 2}{jj, 1}]);
                                        n = datenum(DateString,'yyyy/mm/dd HH:MM');
                                        TIME_ts = [TIME_ts; n];
                                        
                                    end
                                    
                                    startIdx_insitu = datestr(TIME_ts(1,1),'yyyymmdd HH:MM:SS');
                                    startIdx_insitu = str2num(startIdx_insitu(1,1:8));
                                    startIdx_insitu = find (startIdx_insitu == date_list(:,1));
                                    
                                    endIdx_insitu = datestr(TIME_ts(end,1),'yyyymmdd HH:MM:SS');
                                    endIdx_insitu = str2num(endIdx_insitu(1,1:8));
                                    endIdx_insitu = find (endIdx_insitu == date_list(:,1));
                                    
                                    if startStudyInd >= startIdx_insitu && endStudyInd <= endIdx_insitu
                                        startIdx = startStudyInd; endIdx = endStudyInd;
                                        insitu_data_avail = 1;
                                        
                                    elseif startStudyInd >= startIdx_insitu && endStudyInd > endIdx_insitu
                                        startIdx = startStudyInd; endIdx = endIdx_insitu;
                                        insitu_data_avail = 1;
                                        
                                    elseif startStudyInd < startIdx_insitu && endStudyInd <= endIdx_insitu
                                        startIdx = startIdx_insitu; endIdx = endStudyInd;
                                        insitu_data_avail = 1;
                                        
                                    elseif startStudyInd < startIdx_insitu && endStudyInd > endIdx_insitu
                                        startIdx = startIdx_insitu; endIdx = endIdx_insitu;
                                        insitu_data_avail = 1;
                                        
                                    elseif startStudyInd >= endIdx_insitu || endStudyInd <= startIdx_insitu
                                        startIdx = startStudyInd; endIdx = endStudyInd;
                                        insitu_data_avail = 0;
                                        
                                    end
                                    
                                    % Filtering from 'topographic complexity' and 'wetland fraction'
                                    if tc_stn > 10 || wf_stn > 10 || coastline_stn ~=1; insitu_data_avail = 0; end
                                    
                                end
                                
                                if insitu_data_avail == 1
                                    
                                    insituTS_daily =NaN(size(dateNum,1),1);
                                    for  ii = 1:size(dateNum,1)
                                        tempDN = dateNum(ii,1);
                                        temp_abs = abs(tempDN - TIME_ts);
                                        neighIdx = find(temp_abs <= wSize);
                                        
                                        insituTS_daily(ii,1) = nanmean(ts_stn{1, 3}(neighIdx,1));
                                        
                                    end
                                end
                                
                            catch
                                insituTS_daily = NaN(size(insituSM_daily,1),1);
                                
                            end
                            
                        else
                            insituTS_daily = NaN(size(insituSM_daily,1),1);
                            
                        end
                        
                        disp(name_stn);
                        
                        VAR.Station = details_stn;
                        VAR.SOIL = soilProperty;
                        VAR.TIME = dateNum;
                        VAR.SOILM = insituSM_daily;
                        VAR.TS = insituTS_daily;
                        
                        inform_stn_all = [inform_stn_all;inform_stn];
                        
                        % Save file
                        save_filename = [outputFolder,'/', name_stn, '.mat'];
                        save(save_filename,'VAR','-v7.3');
                        
                    end
                    
                end
            end
        end
        
    end  % Loop over stations
    fclose('all');
    
    toc
end % Loop over networks

save_filename = 'IN_SITU_STN_INFORMATION.mat';
save(save_filename,'inform_stn_all','-v7.3');

%% Plotting locations of locations

% load ('IN_SITU_STN_INFORMATION.mat');
% msize = 4; fsize = 12; lw = 1;
% 
% colorScheme = jet(no_networks);
% no_stations = length(inform_stn_all);
% 
% lat=-89.875:0.25:90;
% lon=-179.875:0.25:180;
% [lon, lat] = meshgrid(lon, lat);
% lat=flipud(lat);
% latlim=[-60 75]; lonlim=[-180 180]; % you can change this latlim and lonlim to define the window you want to show
% coast=load('coast');
% load worldlo
% 
% figure('units','normalized','outerposition',[0 0 1 1]);    
%     
% axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
%     'MapLonLimit',lonlim,'MLineLocation',60,...
%     'PLineLocation',30,...
%     'MLabelParallel','south')
% 
% hold on
% 
% h = displaym(POline);
% set(h,'color','k')
% 
% map_data = NaN*ones(720,1440);
% 
% pcolorm(lat,lon,map_data);
% framem('FEdgeColor','black','FLineWidth',1)
% mlabel('MLabelLocation',60,'FontSize',8)
% plabel('PLabelLocation',30,'FontSize',8)
% axis off
% axis tight
% 
% msize = 3; lw = 0.1;
% no_stn_network=[];
% for i=1:no_stations
%     
%     networkIdx = strmatch(inform_stn_all{i,1}, networkNames);
%     h(networkIdx) = plotm(inform_stn_all{i,3}, inform_stn_all{i,4},...
%         'r+','MarkerSize', msize,'LineWidth',lw);    
%     
%     set(h(networkIdx),'Color',colorScheme(networkIdx,:));    
%     
%     stnInNetwork = strmatch(inform_stn_all{i,1}, char(inform_stn_all{:,1}));    
%     no_stn_network(networkIdx) = length(stnInNetwork);
% 
% end
% 
% no_stn_network = no_stn_network';
% 
% hold off
% 
% title('Locations of stations in various networks');
% 
% set(gca,'fontsize',fsize);
% set(findall(gcf,'type','text'),'fontSize',fsize);
% 
% % saveas(gcf,'stns_network','fig');
% 
% zeroIdx = find(no_stn_network == 0);
% h(1:zeroIdx) = [];
% networkNames(zeroIdx,:) = [];
% no_stn_network(zeroIdx,:) = [];
% 
% hleg = legend(h(1,:),...    
%     [networkNames(:,1:end),num2str(no_stn_network)]);    
% 
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Interpreter', 'none','Location','EastOutside',...
%     'fontSize',5);
%     
% saveas(gcf,'stns_network','tif');
% 
% close all   


