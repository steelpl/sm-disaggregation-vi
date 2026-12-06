% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare MODIS VI at both scales

clear; close all; clc;

RES = 'MED'; % Spatial resolution'COA' , 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'COA') == 1    
    noRows = 5; noCols = 5; % for 'COA'
    cellSizeTobe = 0.25; % in degree
    
elseif strcmp(RES,'MED') == 1    
    noRows = 25; noCols = 25; % for 'MED'
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1
    noRows = 125; noCols = 125; % for 'FINE'
    cellSizeTobe = 0.01; % in degree
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);

% To make the list of date from date to date
from_year = 2001; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start / end date of timeseries
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Input Start Date
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % Input End Date
date_list_selected = date_list(startInd:endInd,:);

load('OBSTIME_COA_daily.mat')
dateNumsSM =[]; % date number of satellite SM obs time in UTC
for i = 1:endInd-startInd+1    
    tempObstime = obstime_crop(:,:,i);
    tempObstime = nanmean(tempObstime(:));
    dateNumsSM =[dateNumsSM;tempObstime];
    
end

nanx = isnan(dateNumsSM);
t    = 1:numel(dateNumsSM);
dateNumsSM(nanx) = interp1(t(~nanx), dateNumsSM(~nanx), t(nanx));

if isnan(dateNumsSM(end,1)) == 1
    dateNumsSM(end,1) = dateNumsSM(end-1,1) + 1;
    
end

% (1) Reading fine VI at grid where the station is
inputVI = ['MODIS_VI_',RES];

folderList = dir([inputVI,'/*',VI,'*.tif']);
noCases = length(folderList);

fileList = cell(noCases,1);
for i=1:noCases
    fileList(i,1) = cellstr(folderList(i).name);
end

yyyyDoy_all = cell2mat(fileList);
yyyyDoy_all = yyyyDoy_all(:,10:16);
yyyyDoy_all = str2num(yyyyDoy_all);
yyyyDoy_all = unique(yyyyDoy_all);

vi_16day = single(NaN(noRows,noCols,size(yyyyDoy_all,1)));
k = 1;
dateNumsVI = [];
for i = 1:size(yyyyDoy_all,1)
    
    yyyy = num2str(yyyyDoy_all(i,1));
    DOY = str2num(yyyy(1,5:7)); % Day of year
    yyyy = str2num(yyyy(1,1:4)); % year
    
    yyyyDoy = num2str(yyyyDoy_all(i,1));   
    firstDOY = str2num(yyyyDoy(1,5:7)); % DOY    
    
    dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
        yyyy==date_list(:,3));
    
    yyyymmdd = date_list(dateIdx,1); % number
    yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
    yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
    
    dateNumsVI = [dateNumsVI;yyyymmdd_datenum];
    
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*','Quality','*.tif']);
    tempQC = geotiffread([inputVI,'/',files(1).name]);
    
    tempQC = dec2bin(tempQC,16);
    
%     tempQC_All = tempQC(:,15:16); tempQC_All = bin2dec(tempQC_All);    
    tempQC_VI = tempQC(:,11:14); tempQC_VI = bin2dec(tempQC_VI);   
    
    qualChk = uint16(zeros(size(tempQC,1),1));
    qualChk(tempQC_VI <= 1) = 1; % good quality
    qualChk = reshape(qualChk, noRows, noCols);
    
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*',VI,'*.tif']);
    vi = geotiffread([inputVI,'/',files(1).name]);
    %     tempvi_noqual = single(tempvi);tempvi_noqual(tempvi_noqual==-3000) = NaN; tempvi_noqual = tempvi_noqual*0.0001;
    vi = single(vi);vi(vi==-3000 | qualChk ~=1) = NaN; vi = vi*0.0001;
    vi(vi<0) = NaN;
    %     try
    %         [tempvi,~,~] = deleteoutliers(tempvi(:),0.05,1); % To remove outliers which is out of 95% confidence level
    %         tempvi = reshape(tempvi,noCells*3,noCells*3,[]);
    %     catch
    %     end
    %
    %     try
    %         tempvi = knnimpute(tempvi);
    %     catch
    %     end
    
    % subplot(1,2,1)
    % imagesc(tempvi_noqual); colorbar
    % title('Original')
    % axis square
    %
    % subplot(1,2,2)
    % imagesc(tempvi); colorbar
    % title('Quality flag applied')
    % axis square
    
    % Day of Year (DOY)
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*day*.tif']);
    DOY = geotiffread([inputVI,'/',files(1).name]);
    
    DOYs = unique(DOY(:));
    DOYs(DOYs < firstDOY | DOYs > 366) = [];
    for j = 1:size(DOYs,1)
        
        dateIdx = find(DOYs(j,1)==date_list(:,2) &... % date index in 'date_list
            yyyy==date_list(:,3));
        yyyymmdd = date_list(dateIdx,1); % number
        testIdx = find(yyyymmdd == date_list_selected(:,1));
        if ~isempty(testIdx) == 1
            
            temp_vi = vi;
            temp_vi(DOY ~=  DOYs(j,1)) = NaN;
            %             temp_b01 = temp_b01(51:200,51:200);
            %             temp_b01(isnan(REF_0005_MD)) = NaN;
            
                       
            %             % Plotting vi
            
            %             imagesc(temp_vi)            
            %             caxis([0 1])
            %             colorbar('YTick',0:0.2:1);
            %             axis square
            %             title (['VI_',num2str(yyyymmdd)],'interpreter','none')                                  
           
            
            % Saving data
            fWaterRate(isnan(DEM_MD.Z)) = NaN;
            fi_fine(:,:,testIdx) = fun_double2int(fWaterRate);
            
            full_refilename = [outputFolder,'/','FI_MODIS_',num2str(yyyymmdd),'.tif'];
            geotiffwrite(full_refilename, fWaterRate, R);
            
            % Saving images
            FI = GRIDobj(full_refilename);
            FI.Z(isnan(FI.Z)) =9999;
            
            imagesc(FI);
            hold on
            plot(boundary(:,1), boundary(:,2),'k')
            hold off
            colormap(cbr_fI)
            caxis([0 1])
            hC = colorbar;
            ylabel(hC,'Water Fraction (0-1)')
            title(['Date: ',num2str(yyyymmdd)]);
            
            xlabel('Lon'); ylabel('Lat');
            
            export_fig(gcf,['Results_figures/FI_8D/','Flood Inundation_',num2str(yyyymmdd)],'-tif','-nocrop');
            
        end
        
    end % end loop over DOY
    
    
    
    
    
    
    
    
    
    
    vi_16day(:,:,k) = single(vi);
    
    k = k+1;
    
end

warning('off','all')
vi_16day_smoothn = smoothn(vi_16day,10^-6, 'robust');

for i = 1:size(vi_16day_smoothn,3)
    tempVI = vi_16day_smoothn(:,:,i);
    
    %     subplot(1,2,1)
    %     imagesc(tempVI); colorbar
    
    %     subplot(1,2,2)
    tempVI = imguidedfilter(tempVI);
    %     imagesc(tempVI); colorbar
    
    vi_16day_smoothn(:,:,i) = tempVI;
    
end

% for row  = 1:noRows
%     tic
%     disp(num2str(row));
%     for col = 1:noCols
%         v = vi_16day_smoothn(row, col,:); v = v(:); v = double(v);
%         v = sgolayfilt(v,6,9);
%         vi_16day_smoothn(row, col,:) = v;
%     end
%     toc
% end

% Linearly interpolating 16-day VI into daily VI
x = dateNumsVI;
xq = dateNumsSM;
vi_daily = single(NaN(noRows,noCols,size(xq,1))); % interpolated vi
for row  = 1:noRows
    tic
    disp(num2str(row));
    for col = 1:noCols
        v = vi_16day_smoothn(row, col,:); v = v(:);
        tempValue =  interp1(x,v,xq);
        %         disp(num2str(sum(~isnan(tempValue))))
        %         noData = [noData;sum(~isnan(tempValue))];
        vi_daily(row, col,:) = tempValue;
    end
    toc
end

if strcmp(RES,'COA') == 1
    vi_daily = vi_daily(2:end-1,2:end-1,:);
    
elseif strcmp(RES,'MED') == 1
    vi_daily = vi_daily(6:end-5,6:end-5,:);
    
elseif strcmp(RES,'FINE') == 1
    vi_daily = vi_daily(26:end-25,26:end-25,:);
    
end

save_filename = [VI,'_',RES,'_daily','.mat'];
save(save_filename,'vi_daily','-v7.3');



% clear; close all; clc;
%
% RES = 'MED'; % Spatial resolution'COA' , 'MED' or 'FINE'
% VI = 'NDVI'; % Vagetation index to handle
%
% cellSizeCoarse = 0.25; % in degree
% if strcmp(RES,'COA') == 1
%     noRows = 5; noCols = 5; % for 'COA'
%     cellSizeTobe = 0.25; % in degree
%     
% elseif strcmp(RES,'MED') == 1    
%     noRows = 25; noCols = 25; % for 'MED'
%     cellSizeTobe = 0.05; % in degree
%     
% elseif strcmp(RES,'FINE') == 1
%     noRows = 125; noCols = 125; % for 'FINE'
%     cellSizeTobe = 0.01; % in degree
%     
% end
% cellSizeRatio =cellSizeCoarse/cellSizeTobe;
% noCells = round(cellSizeRatio);
% 
% % To make the list of date from date to date
% from_year = 2001; to_year = 2020;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% % Start / end date of timeseries
% startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Input Start Date
% endDate = 20111231; endInd = find(endDate == date_list(:,1)); % Input End Date
% 
% load('OBSTIME_COA_daily.mat')
% dateNumsSM =[]; % date number of satellite SM obs time in UTC
% for i = 1:endInd-startInd+1    
%     tempObstime = obstime_crop(:,:,i);
%     tempObstime = nanmean(tempObstime(:));
%     dateNumsSM =[dateNumsSM;tempObstime];
%     
% end
% 
% nanx = isnan(dateNumsSM);
% t    = 1:numel(dateNumsSM);
% dateNumsSM(nanx) = interp1(t(~nanx), dateNumsSM(~nanx), t(nanx));
% 
% if isnan(dateNumsSM(end,1)) == 1
%     dateNumsSM(end,1) = dateNumsSM(end-1,1) + 1;
%     
% end
% 
% % (1) Reading fine VI at grid where the station is
% inputVI = ['MODIS_VI_',RES];
% 
% folderList = dir([inputVI,'/*',VI,'*.tif']);
% noCases = length(folderList);
% 
% fileList = cell(noCases,1);
% for i=1:noCases
%     fileList(i,1) = cellstr(folderList(i).name);
% end
% 
% yyyyDoy_all = cell2mat(fileList);
% yyyyDoy_all = yyyyDoy_all(:,10:16);
% yyyyDoy_all = str2num(yyyyDoy_all);
% yyyyDoy_all = unique(yyyyDoy_all);
% 
% vi_16day = single(NaN(noRows,noCols,size(yyyyDoy_all,1)));
% k = 1;
% dateNumsVI = [];
% for i = 1:size(yyyyDoy_all,1)
%     
%     yyyy = num2str(yyyyDoy_all(i,1));
%     DOY = str2num(yyyy(1,5:7)); % Day of year
%     yyyy = str2num(yyyy(1,1:4)); % year
%     
%     dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
%         yyyy==date_list(:,3));
%     
%     yyyymmdd = date_list(dateIdx,1); % number
%     yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
%     yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
%     
%     dateNumsVI = [dateNumsVI;yyyymmdd_datenum];
%     
%     files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*','Quality','*.tif']);
%     tempQC = geotiffread([inputVI,'/',files(1).name]);
%     
%     tempQC = dec2bin(tempQC,16);
%     
% %     tempQC_All = tempQC(:,15:16); tempQC_All = bin2dec(tempQC_All);    
%     tempQC_VI = tempQC(:,11:14); tempQC_VI = bin2dec(tempQC_VI);   
%     
%     qualChk = uint16(zeros(size(tempQC,1),1));
%     qualChk(tempQC_VI <= 1) = 1; % good quality
%     qualChk = reshape(qualChk, noRows, noCols);   
%     
%     files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*',VI,'*.tif']);
%     tempvi = geotiffread([inputVI,'/',files(1).name]);    
% %     tempvi_noqual = single(tempvi);tempvi_noqual(tempvi_noqual==-3000) = NaN; tempvi_noqual = tempvi_noqual*0.0001;
%     tempvi = single(tempvi);tempvi(tempvi==-3000 | qualChk ~=1) = NaN; tempvi = tempvi*0.0001;
%     tempvi(tempvi<0) = NaN;        
% %     try
% %         [tempvi,~,~] = deleteoutliers(tempvi(:),0.05,1); % To remove outliers which is out of 95% confidence level
% %         tempvi = reshape(tempvi,noCells*3,noCells*3,[]);
% %     catch
% %     end
% %     
% %     try
% %         tempvi = knnimpute(tempvi);
% %     catch
% %     end       
%     
% % subplot(1,2,1)    
% % imagesc(tempvi_noqual); colorbar    
% % title('Original')
% % axis square
% % 
% % subplot(1,2,2)    
% % imagesc(tempvi); colorbar    
% % title('Quality flag applied')
% % axis square
% 
% 
%     vi_16day(:,:,k) = single(tempvi);
%     
%     k = k+1;
%     
% end
% 
% warning('off','all')
% vi_16day_smoothn = smoothn(vi_16day,10^-6, 'robust');
% 
% for i = 1:size(vi_16day_smoothn,3)
%     tempVI = vi_16day_smoothn(:,:,i);
%     
% %     subplot(1,2,1)
% %     imagesc(tempVI); colorbar
%     
% %     subplot(1,2,2)
%     tempVI = imguidedfilter(tempVI);
% %     imagesc(tempVI); colorbar
%     
%     vi_16day_smoothn(:,:,i) = tempVI;
%     
% end
% 
% % for row  = 1:noRows
% %     tic
% %     disp(num2str(row));
% %     for col = 1:noCols
% %         v = vi_16day_smoothn(row, col,:); v = v(:); v = double(v);
% %         v = sgolayfilt(v,6,9);
% %         vi_16day_smoothn(row, col,:) = v;
% %     end
% %     toc
% % end
% 
% % Linearly interpolating 16-day VI into daily VI
% x = dateNumsVI; 
% xq = dateNumsSM;   
% vi_daily = single(NaN(noRows,noCols,size(xq,1))); % interpolated vi
% for row  = 1:noRows
%     tic
%     disp(num2str(row));
%     for col = 1:noCols
%         v = vi_16day_smoothn(row, col,:); v = v(:);
%         tempValue =  interp1(x,v,xq);
% %         disp(num2str(sum(~isnan(tempValue))))
% %         noData = [noData;sum(~isnan(tempValue))];
%         vi_daily(row, col,:) = tempValue;
%     end
%     toc
% end
% 
% if strcmp(RES,'COA') == 1    
%     vi_daily = vi_daily(2:end-1,2:end-1,:);    
%     
% elseif strcmp(RES,'MED') == 1
%     vi_daily = vi_daily(6:end-5,6:end-5,:);
%     
% elseif strcmp(RES,'FINE') == 1    
%     vi_daily = vi_daily(26:end-25,26:end-25,:);    
%     
% end
% 
% save_filename = [VI,'_',RES,'_daily','.mat'];
% save(save_filename,'vi_daily','-v7.3');