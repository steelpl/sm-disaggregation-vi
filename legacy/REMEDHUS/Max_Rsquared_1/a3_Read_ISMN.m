% Scriped by : Seokhyeon Kim
% Date : 23-09-2014
% Matlab version : R2013b
% Objectives : Read Global in-situ data from ISMN and save each data in a file

clear; close all; clc;

min_obs = 10; % minimum overlap period to be considered
w_size = 0.25; % one-side size in datenumber
                      % e.g. 0.25 = 6 hours => both: 6x2 = 12 hours
                      % e.g. 0.125 = 3 hours => both: 3x2 = 6 hours
                      % e.g. 0.0625 = 1.5 hours => both: 1.5x2 = 3 hours

cellSizeCOA = 0.25; cellSizeMED = 0.05; cellSizeFINE = 0.01;

a = 41.00; b = 41.75; % Latitude boundary
c = -5.75; d = -5.00; % Longitude boundary

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'

input='ISMN'; % input folder in-situ SM
output='INSU_SM'; % output folder
mkdir(['',output,'']) % make the output folder

% To make the list of date from date to date
date_list = FUN_GenDateList(2001, 2020);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startStudy = 20100101; startStudyInd = find(startStudy == date_list(:,1)); % Start date of data
endStudy = 20111231; endStudyInd = find(endStudy == date_list(:,1));% End date of data
startIDX = find(endStudy == date_list_selected(:,1));

load('OBSTIME_COA_daily.mat')
data_datenum =[]; % date number of satellite SM obs time in UTC
for i = 1:size(date_list_selected,1)    
    tempObstime = obstime_crop(:,:,i);
    tempObstime = nanmean(tempObstime(:));
    data_datenum =[data_datenum;tempObstime];
    
end

nanx = isnan(data_datenum);
t    = 1:numel(data_datenum);
data_datenum(nanx) = interp1(t(~nanx), data_datenum(~nanx), t(nanx));

data_datenum(1:startStudyInd-1,:) = [];

if isnan(data_datenum(end,1)) == 1
    data_datenum(end,1) = data_datenum(end-1,1) + 1;
    
end

% data_datenum =[];
% for i = startStudyInd:endStudyInd    
%     
%     DateString = [num2str(date_list(i,1)), '013000']; % Descending
%     tempDN = datenum(DateString,'yyyymmddHHMMSS');
%     data_datenum =[data_datenum;tempDN];
%     
% end

% Get information of input folder
networkList = dir(input);
networkNames = struct2cell(networkList)';
networkNames = char(networkNames(3:end,1));
no_networks = size(networkNames,1);
station_inform_all = {};
for Network=1:no_networks
    tic
    eval(['folder_network =''',input,'/',networkList(Network+2).name,''';']);
    stationList = dir(folder_network);
    no_stations = length(stationList) - 2;
    
    for Station=1:no_stations
        
        % Station soil property
        eval(['folder_station =''',folder_network,'/',stationList(Station+2).name,''';']);        
        
        static_fileFilter = [folder_station,'/','*_','static','_*.csv'];
        static_fileStruct = dir(static_fileFilter);
        
        if isempty(static_fileStruct) == 0
            checkFileName = struct2cell(static_fileStruct)';
            checkFileName = char(checkFileName(1,1));
            
            eval(['static_Fullfilename =''',folder_station,'/',checkFileName,''';']);
            fileID = fopen(static_Fullfilename,'r');
            
            formatSpec1 = '%*s %*s %*s %*f %f %f';
            Details = textscan(fileID, formatSpec1,...
                'HeaderLines',8,...
                'Delimiter', ',','MultipleDelimsAsOne',1);
            
            fclose(fileID);
            
            Stn_Soil = [Details{1, 1}(1:5,1),Details{1, 2}(1:5,1)];
            
        else
            Stn_Soil = [];
            
        end
        
        % Surface soil moisture        
        sm_fileFilter = [folder_station,'/','*_','sm','_*.stm'];
        sm_fileStruct = dir(sm_fileFilter);
        
        % Land surface temperature
        ts_fileFilter = [folder_station,'/','*_','ts','_*.stm'];
        ts_fileStruct = dir(ts_fileFilter);
        
        if isempty(sm_fileStruct) == 0 
            
            checkFileName = struct2cell(sm_fileStruct)';
            checkFileName = char(checkFileName(1,1));
            formatSpec = '%s %s %s %s %f %f %s %u %s';
            Details = textscan(checkFileName, formatSpec,...
                'Delimiter', '_');
            networkName = char(Details{1,1});
            stationName = char(Details{1,3});
            measureDepth = Details{1, 6};
            
            if measureDepth <= 0.1 % measuring depth is less than 10 cm
                sm_fileFilter = [folder_station,'/','*_','sm','_*',num2str(Details{1,6}),'*.stm'];
                sm_fileStruct = dir(sm_fileFilter);
                sm_fileNames = struct2cell(sm_fileStruct)';
                sm_fileNames = sm_fileNames(:,1);                
                
                ts_fileFilter = [folder_station,'/','*_','ts','_*',num2str(Details{1,6}),'*.stm'];
                ts_fileStruct = dir(ts_fileFilter);
                ts_fileNames = struct2cell(ts_fileStruct)';
                ts_fileNames = ts_fileNames(:,1);
                
                [m, n] = size(sm_fileNames);
                
                for k = 1:m
                    
                    sm_fileName = sm_fileNames{k,1};
                    eval(['sm_Fullfilename =''',folder_station,'/',sm_fileName,''';']);
                    fileID = fopen(sm_Fullfilename,'r');
                    
                    endRow = 1;
                    formatSpec1 = '%*s %*s %*s %*s %*s %*s %s %f %f %f %*f %*f %*f';
                    Details = textscan(fileID, formatSpec1,...
                        endRow, 'Delimiter', ' ','MultipleDelimsAsOne',1);
                    
                    if k == 1
                        Stn_name = [networkName,'_',stationName];
                    elseif k > 1
                        Stn_name = [networkName,'_',stationName,'_',num2str(k-1)];
                    end
                    
                    Stn_Lat = num2cell(Details{:, 2});
                    Stn_Lon = num2cell(Details{:, 3});
                    Stn_Ele = num2cell(Details{:, 4});
                    
                    Stn_ROW_global = ceil(((90-Stn_Lat{1, 1})/cellSizeCOA)); 
                    Stn_COL_global = ceil(((180+Stn_Lon{1, 1})/cellSizeCOA));                    
                    tc_stn = tc(Stn_ROW_global, Stn_COL_global); 
                    wf_stn = wf(Stn_ROW_global, Stn_COL_global);
                    
                    % Local matrix indices
                    ROW_COA = ceil((b - Stn_Lat{1, 1})/cellSizeCOA);
                    ROW_MED = ceil((b - Stn_Lat{1, 1})/cellSizeMED);
                    ROW_FINE = ceil((b - Stn_Lat{1, 1})/cellSizeFINE);                    
                    
                    COL_COA = ceil((Stn_Lon{1, 1} - c)/cellSizeCOA);
                    COL_MED = ceil((Stn_Lon{1, 1} - c)/cellSizeMED);
                    COL_FINE = ceil((Stn_Lon{1, 1} - c)/cellSizeFINE);                    
                    
                    station_details=[Stn_name,Stn_Lat,Stn_Lon,Stn_Ele, measureDepth];
                    station_inform=[networkName, Stn_name,Stn_Lat,Stn_Lon,Stn_Ele, measureDepth,...
                        ROW_COA,COL_COA,ROW_MED,COL_MED,ROW_FINE,COL_FINE];                    
                    
                    fclose(fileID);
                    
                    fileID = fopen(sm_Fullfilename,'r');
                    formatSpec2 = '%s %s %*s %*s %*s %*s %*s %*f %*f %*f %*f %*f %f %s %s %*[^\r]';
                    Stn_sm = textscan(fileID, formatSpec2,...
                        'Delimiter', ' ','MultipleDelimsAsOne',1);
                    fclose(fileID);
                    nodata_sm = length(Stn_sm{1,1});
                    % non-flagged data
                    QC = zeros(nodata_sm,1);
                    goodQuality = strmatch('G', char(Stn_sm{1, 4}));
                    QC(goodQuality) = 1;
                    Stn_sm{1, 3} (QC == 0) = NaN;
                    
                    % Soil moisture
                    nr_non_nans = ~isnan(Stn_sm{1, 3});
                    nr_non_nans = sum(nr_non_nans,1);
                    insitu_data_avail = 0;
                    if nr_non_nans > min_obs
                        formatIn = 'yyyy/mm/dd HH:MM';
                        TIME = [];
                        for jj=1:nodata_sm
                            DateString = char([Stn_sm{1, 1}{jj, 1},' ',Stn_sm{1, 2}{jj, 1}]);
                            n = datenum(DateString,formatIn);
                            TIME = [TIME; n];
                        end
                        
                        startIdx_insitu = datestr(TIME(1,1),'yyyymmdd HH:MM:SS');
                        startIdx_insitu = str2num(startIdx_insitu(1,1:8));
                        startIdx_insitu = find (startIdx_insitu == date_list(:,1));
                        
                        endIdx_insitu = datestr(TIME(end,1),'yyyymmdd HH:MM:SS');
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
                        if tc_stn > 10 || wf_stn > 10; insitu_data_avail = 0; end
                        
                    end
                    
                    if insitu_data_avail == 1
                        no_days = endIdx - startIdx + 1;
                        
%                         stn_time_num_UTC = TIME;
%                         stn_time_str_UTC = datestr(stn_time_num_UTC,'yyyymmddHHMMSS');
                        
%                         temp_datestr = datestr(stn_time_num_UTC,'yyyy/mm/dd HH:MM:SS');
%                         [~,SMT] = UTC2SolarApparentTime(temp_datestr,Stn_Lat{1, 1});
%                         stn_time_num_SMT = datenum(SMT,'yyyy/mm/dd HH:MM:SS');
%                         stn_time_str_SMT = datestr(stn_time_num_SMT,'yyyymmddHHMMSS');
                        
                        value_insitu_sm_daily =NaN(size(data_datenum,1),1);
                        for  ii = 1:size(data_datenum,1)
                            tempDN = data_datenum(ii,1);
                            temp_abs = abs(tempDN - TIME);
                            neighIdx = find(temp_abs <= w_size);
                            %                             [c, pass_idx] = min(temp_abs); %index of closest value
                            
                            %                             if c <= 1/24 % within an hour
                            value_insitu_sm_daily(ii,1) = nanmean(Stn_sm{1, 3}(neighIdx,1));
                            %                             end
                        end
                    end
                    
                    if isempty(ts_fileNames) ~= 1
                        
                        try
                            ts_fileName = ts_fileNames{k,1};
                            eval(['ts_Fullfilename =''',folder_station,'/',ts_fileName,''';']);
                            fileID = fopen(ts_Fullfilename,'r');
                            
                            formatSpec2 = '%s %s %*s %*s %*s %*s %*s %*f %*f %*f %*f %*f %f %s %s %*[^\r]';
                            Stn_ts = textscan(fileID, formatSpec2,...
                                'Delimiter', ' ','MultipleDelimsAsOne',1);
                            fclose(fileID);
                            nodata_ts = length(Stn_ts{1,1});
                            % non-flagged data
                            QC = zeros(nodata_ts,1);
                            goodQuality = strmatch('G', char(Stn_ts{1, 4}));
                            QC(goodQuality) = 1;
                            Stn_ts{1, 3} (QC == 0) = NaN;
                            
                            % Land surface temperature
                            nr_non_nans = ~isnan(Stn_ts{1, 3});
                            nr_non_nans = sum(nr_non_nans,1);
                            insitu_data_avail = 0;
                            if nr_non_nans > min_obs
                                formatIn = 'yyyy/mm/dd HH:MM';
                                TIME = [];
                                for jj=1:nodata_sm
                                    DateString = char([Stn_ts{1, 1}{jj, 1},' ',Stn_ts{1, 2}{jj, 1}]);
                                    n = datenum(DateString,formatIn);
                                    TIME = [TIME; n];
                                end
                                
                                startIdx_insitu = datestr(TIME(1,1),'yyyymmdd HH:MM:SS');
                                startIdx_insitu = str2num(startIdx_insitu(1,1:8));
                                startIdx_insitu = find (startIdx_insitu == date_list(:,1));
                                
                                endIdx_insitu = datestr(TIME(end,1),'yyyymmdd HH:MM:SS');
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
                                if tc_stn > 10 || wf_stn > 10; insitu_data_avail = 0; end
                                
                            end
                            
                            if insitu_data_avail == 1
                                no_days = endIdx - startIdx + 1;
                                
%                                 stn_time_num_UTC = TIME;
%                                 stn_time_str_UTC = datestr(stn_time_num_UTC,'yyyymmddHHMMSS');
%                                 
%                                 temp_datestr = datestr(stn_time_num_UTC,'yyyy/mm/dd HH:MM:SS');
%                                 [~,SMT] = UTC2SolarApparentTime(temp_datestr,Stn_Lat{1, 1});
%                                 stn_time_num_SMT = datenum(SMT,'yyyy/mm/dd HH:MM:SS');
%                                 stn_time_str_SMT = datestr(stn_time_num_SMT,'yyyymmddHHMMSS');
                                
                                value_insitu_ts_daily =NaN(size(data_datenum,1),1);
                                for  ii = 1:size(data_datenum,1)
                                    tempDN = data_datenum(ii,1);
                                    temp_abs = abs(tempDN - TIME);
                                    neighIdx = find(temp_abs <= w_size);
                                    %                                     [c, pass_idx] = min(temp_abs); %index of closest value
                                    
                                    %                                     if c <= 1/24 % within an hour
                                    value_insitu_ts_daily(ii,1) = nanmean(Stn_ts{1, 3}(neighIdx,1));
                                    
                                    %                                     end
                                end
                            end
                        catch
                            value_insitu_ts_daily = NaN(size(value_insitu_sm_daily,1),1);
                            
                        end
                        
                        
                        
                    else
                        value_insitu_ts_daily = NaN(size(value_insitu_sm_daily,1),1);
                        
                    end
                    
                    nr_non_nans = ~isnan(value_insitu_sm_daily(:,1));
                    nr_non_nans = sum(nr_non_nans,1);
                    if nr_non_nans >= min_obs
                        VAR.Station = station_details;
                        VAR.SOIL = Stn_Soil;
                        VAR.TIME = data_datenum;
                        VAR.SOILM = value_insitu_sm_daily;
                        VAR.TS = value_insitu_ts_daily;
                        
                         station_inform_all = [station_inform_all;station_inform];
                        
                        % Save file
                        save_filename = [output,'/', VAR.Station{1, 1}, '.mat'];
                        save(save_filename,'VAR','-v7.3');
                    end
                end
            end
        end
        
    end  % Loop over stations
    fclose('all')
    toc
end % Loop over networks

save_filename = 'IN_SITU_STN_INFORMATION.mat';
save(save_filename,'station_inform_all','-v7.3');
% 
% % Plotting locations of locations
% load ('IN_SITU_STN_INFORMATION.mat');
% msize = 4; fsize = 12; lw = 1;
% 
% colorScheme = jet(no_networks);
% no_stations = length(station_inform_all);
% 
% lat=[-89.875:0.25:90];
% lon=[-179.875:0.25:180];
% [lon lat]=meshgrid(lon,lat);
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
%     networkIdx = strmatch(station_inform_all{i,1}, networkNames);
%     h(networkIdx) = plotm(station_inform_all{i,3}, station_inform_all{i,4},...
%         'r+','MarkerSize', msize,'LineWidth',lw);    
%     set(h(networkIdx),'Color',colorScheme(networkIdx,:));    
%     stnInNetwork = strmatch(station_inform_all{i,1}, char(station_inform_all{:,1}));    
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
% saveas(gcf,'stns_network','fig');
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








% clear; close all; clc;
% 
% min_obs = 100; % minimum overlap period to be considered
% 'sm' = 'sm'; % Variable name to read
% 
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% cellSizeCoarse = 0.25;
% 
% input='GR_SM_GLOBAL'; % input folder in-situ SM
% output='INSU_SM'; % output folder
% mkdir(['',output,'']) % make the output folder
% 
% % To make the list of date from date to date
% date_list = FUN_GenDateList(2001, 2020);
% startStudy = 20130101; startStudyInd = find(startStudy == date_list(:,1)); % Start date of data
% endStudy = 20151231; endStudyInd = find(endStudy == date_list(:,1));% End date of data
% 
% data_datenum =[];
% for i = startStudyInd:endStudyInd    
%     DateString = [num2str(date_list(i,1)), '013000']; % Descending
%     tempDN = datenum(DateString,'yyyymmddHHMMSS');
%     data_datenum =[data_datenum;tempDN];
%     
% end
% 
% % Get information of input folder
% networkList = dir(input);
% networkNames = struct2cell(networkList)';
% networkNames = char(networkNames(3:end,1));
% no_networks = length(networkNames);
% station_inform_all = {};
% for Network=1:no_networks
%     tic
%     eval(['folder_network =''',input,'/',networkList(Network+2).name,''';']);
%     stationList = dir(folder_network);
%     no_stations = length(stationList) - 2;
%     
%     for Station=1:no_stations
%         eval(['folder_station =''',folder_network,'/',stationList(Station+2).name,''';']);        
%         sm_fileFilter = [folder_station,'/','*_','sm','_*.stm'];
%         sm_fileStruct = dir(sm_fileFilter);
%         
%         if isempty(sm_fileStruct) == 0
%             checkFileName = struct2cell(sm_fileStruct)';
%             checkFileName = char(checkFileName(1,1));
%             formatSpec = '%s %s %s %s %f %f %s %u %s';
%             Details = textscan(checkFileName, formatSpec,...
%                 'Delimiter', '_');
%             networkName = char(Details{1,1});
%             stationName = char(Details{1,3});
%             measureDepth = Details{1, 6};
%             
%             if measureDepth <= 0.1 % measuring depth is less than 10 cm
%                 sm_fileFilter = [folder_station,'/','*_','sm','_*',num2str(Details{1,6}),'*.stm'];
%                 sm_fileStruct = dir(sm_fileFilter);
%                 fileNames = struct2cell(sm_fileStruct)';
%                 fileNames = fileNames(:,1);
%                 
%                 [m, n] = size(fileNames);
%                 
%                 for k = 1:m
%                     sm_fileName = fileNames{k,1};
%                     eval(['sm_Fullfilename =''',folder_station,'/',sm_fileName,''';']);
%                     fileID = fopen(sm_Fullfilename,'r');
%                     
%                     endRow = 1;
%                     formatSpec1 = '%*s %*s %*s %*s %*s %*s %s %f %f %f %*f %*f %*f';
%                     Details = textscan(fileID, formatSpec1,...
%                         endRow, 'Delimiter', ' ','MultipleDelimsAsOne',1);
%                     
%                     if k == 1
%                         Stn_name = [networkName,'_',stationName];
%                     elseif k > 1
%                         Stn_name = [networkName,'_',stationName,'_',num2str(k-1)];
%                     end
%                     
%                     Stn_Lat = num2cell(Details{:, 2});
%                     Stn_Lon = num2cell(Details{:, 3});
%                     Stn_Ele = num2cell(Details{:, 4});
%                     
%                     Stn_ROW = ceil(((90-Stn_Lat{1, 1})/cellSizeCoarse)); 
%                     Stn_COL = ceil(((180+Stn_Lon{1, 1})/cellSizeCoarse));                    
%                     tc_stn = tc(Stn_ROW, Stn_COL); wf_stn = wf(Stn_ROW, Stn_COL);
%                     
%                     station_details=[Stn_name,Stn_Lat,Stn_Lon,Stn_Ele, measureDepth];
%                     station_inform=[networkName, Stn_name,Stn_Lat,Stn_Lon,Stn_Ele, measureDepth];                    
%                     
%                     fclose(fileID);
%                     
%                     fileID = fopen(sm_Fullfilename,'r');
%                     formatSpec2 = '%s %s %*s %*s %*s %*s %*s %*f %*f %*f %*f %*f %f %s %s %*[^\r]';
%                     Stn_sm = textscan(fileID, formatSpec2,...
%                         'Delimiter', ' ','MultipleDelimsAsOne',1);
%                     fclose(fileID);
%                     nodata = length(Stn_sm{1,1});
%                     % non-flagged data
%                     QC = zeros(nodata,1);
%                     goodQuality = strmatch('G', char(Stn_sm{1, 4}));
%                     QC(goodQuality) = 1;
%                     Stn_sm{1, 3} (QC == 0) = NaN;
%                     
%                     nr_non_nans = ~isnan(Stn_sm{1, 3});
%                     nr_non_nans = sum(nr_non_nans,1);
%                     insitu_data_avail = 0;
%                     if nr_non_nans > min_obs
%                         formatIn = 'yyyy/mm/dd HH:MM';
%                         TIME = [];
%                         for jj=1:nodata
%                             DateString = char([Stn_sm{1, 1}{jj, 1},' ',Stn_sm{1, 2}{jj, 1}]);
%                             n = datenum(DateString,formatIn);
%                             TIME = [TIME; n];
%                         end
%                         
%                         startIdx_insitu = datestr(TIME(1,1),'yyyymmdd HH:MM:SS');
%                         startIdx_insitu = str2num(startIdx_insitu(1,1:8));
%                         startIdx_insitu = find (startIdx_insitu == date_list(:,1));
%                         
%                         endIdx_insitu = datestr(TIME(end,1),'yyyymmdd HH:MM:SS');
%                         endIdx_insitu = str2num(endIdx_insitu(1,1:8));
%                         endIdx_insitu = find (endIdx_insitu == date_list(:,1));
%                         
%                         if startStudyInd >= startIdx_insitu && endStudyInd <= endIdx_insitu
%                             startIdx = startStudyInd; endIdx = endStudyInd;
%                             insitu_data_avail = 1;
%                             
%                         elseif startStudyInd >= startIdx_insitu && endStudyInd > endIdx_insitu
%                             startIdx = startStudyInd; endIdx = endIdx_insitu;
%                             insitu_data_avail = 1;
%                             
%                         elseif startStudyInd < startIdx_insitu && endStudyInd <= endIdx_insitu
%                             startIdx = startIdx_insitu; endIdx = endStudyInd;
%                             insitu_data_avail = 1;
%                             
%                         elseif startStudyInd < startIdx_insitu && endStudyInd > endIdx_insitu
%                             startIdx = startIdx_insitu; endIdx = endIdx_insitu;
%                             insitu_data_avail = 1;
%                             
%                         elseif startStudyInd >= endIdx_insitu || endStudyInd <= startIdx_insitu
%                             startIdx = startStudyInd; endIdx = endStudyInd;
%                             insitu_data_avail = 0;
%                             
%                         end
%                         
%                         % Filtering from 'topographic complexity' and 'wetland fraction'
%                         if tc_stn > 10 || wf_stn > 10; insitu_data_avail = 0; end
%                         
%                     end                    
%                     
%                     if insitu_data_avail == 1
%                         no_days = endIdx - startIdx + 1;
%                         
%                         stn_time_num_UTC = TIME;
%                         stn_time_str_UTC = datestr(stn_time_num_UTC,'yyyymmddHHMMSS');
%                         
%                         temp_datestr = datestr(stn_time_num_UTC,'yyyy/mm/dd HH:MM:SS');
%                         [~,SMT] = UTC2SolarApparentTime(temp_datestr,Stn_Lat{1, 1});
%                         stn_time_num_SMT = datenum(SMT,'yyyy/mm/dd HH:MM:SS');
%                         stn_time_str_SMT = datestr(stn_time_num_SMT,'yyyymmddHHMMSS');
%                         
%                         value_insitu_daily =NaN*ones(size(data_datenum,1),1);
%                         for  ii = 1:size(data_datenum,1)
%                             tempDN = data_datenum(ii,1);
%                             temp_abs = abs(tempDN - stn_time_num_SMT);
%                             [c, pass_idx] = min(temp_abs); %index of closest value
%                             
%                             if c <= 1/24 % within an hour
%                                 value_insitu_daily(ii,1) = Stn_sm{1, 3}(pass_idx,1);
%                             end
%                         end
%                         
%                         nr_non_nans = ~isnan(value_insitu_daily(:,1));
%                         nr_non_nans = sum(nr_non_nans,1);
%                         if nr_non_nans >= min_obs
%                             VAR.Station = station_details;
%                             VAR.TIME_TS = data_datenum;
%                             VAR.TS = value_insitu_daily;                            
%                             
%                             station_inform_all = [station_inform_all;station_inform];
%                             
%                             % Save file
%                             save_filename = [output,'/', VAR.Station{1, 1}, '.mat'];
%                             save(save_filename,'VAR','-v7.3');
%                         end                        
%                     end
%                     
%                 end
%             end
%         end
%     end  % Loop over stations
%     fclose('all')
%     toc
% end % Loop over networks
% 
% save_filename = 'IN_SITU_STN_INFORMATION_TS.mat';
% save(save_filename,'station_inform_all','-v7.3');
% 
% % Plotting locations of locations
% load ('IN_SITU_STN_INFORMATION.mat');
% msize = 4; fsize = 12; lw = 1;
% 
% colorScheme = jet(no_networks);
% no_stations = length(station_inform_all);
% 
% lat=[-89.875:0.25:90];
% lon=[-179.875:0.25:180];
% [lon lat]=meshgrid(lon,lat);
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
%     networkIdx = strmatch(station_inform_all{i,1}, networkNames);
%     h(networkIdx) = plotm(station_inform_all{i,3}, station_inform_all{i,4},...
%         'r+','MarkerSize', msize,'LineWidth',lw);    
%     set(h(networkIdx),'Color',colorScheme(networkIdx,:));    
%     stnInNetwork = strmatch(station_inform_all{i,1}, char(station_inform_all{:,1}));    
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
% saveas(gcf,'stns_network','fig');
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
%     
% close all    
