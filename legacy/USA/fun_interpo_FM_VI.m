function fun_interpo_FM_VI(RES,VI, indices,all_stn_inform,outputFolder)

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start date of timeseries
startDate = 20120801; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20151231; % Input End Date
endInd = find(endDate == date_list(:,1));

cellSizeCoarse = 0.25; % in degree

if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
    cellSizeFine = 0.002604344781574; % in degree
    
elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
    cellSizeFine = 0.01; % in degree
    
end

cellSizeRatio =cellSizeCoarse/cellSizeFine;
noCells = round(cellSizeRatio);

stnidx = indices(1,1);

ROW_stn = all_stn_inform{stnidx,6};
startRow= all_stn_inform{stnidx,10};

COL_stn = all_stn_inform{stnidx,7};
startCol= all_stn_inform{stnidx,11};

filePath =[outputFolder,'/',...
    'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
file_exist_output = exist(filePath, 'file');

if file_exist_output == 2
    return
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

vi_fine = single(NaN*ones(noCells*3,noCells*3,size(yyyyDoy_all,1)));
k = 1;
for i = 1:size(yyyyDoy_all,1)
    %     yyyy = num2str(yyyyDoy_all(i,1));
    %     DOY = str2num(yyyy(1,5:7)); % Day of year
    %     yyyy = str2num(yyyy(1,1:4)); % year
    %
    %     dateIdx = find(DOY==date_list(:,2) &... % date index in 'date_list
    %         yyyy==date_list(:,3));
    %
    %     yyyymmdd = date_list(dateIdx,1) % number
    %     yyyymmdd_datenum = datenum(num2str(yyyymmdd),'yyyymmdd');
    %     yyyymmdd_datenum  = yyyymmdd_datenum+7.5;
    
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*','Quality','*.tif']);
    tempQC = geotiffread([inputVI,'/',files(1).name]);    
    tempQC = tempQC(startRow-noCells:startRow+2*noCells-1,...
        startCol-noCells:startCol+2*noCells-1);    
    tempQC = dec2bin(tempQC,16);
    
    tempQC_All = tempQC(:,1:2); tempQC_All = bin2dec(tempQC_All);
    %     tempQC_All = reshape(tempQC_All, 2525, 5825);
    tempQC_VI = tempQC(:,3:6); tempQC_VI = bin2dec(tempQC_VI);
    %     tempQC_VI = reshape(tempQC36, 101, 233);    
    
    qualChk = uint16(zeros(size(tempQC,1),1));
    qualChk(tempQC_VI <= 12) = 1; % good quality
    qualChk = reshape(qualChk, 75, 75);
    %     qualChk = reshape(qualChk, 2525, 5825);
    
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*',VI,'*.tif']);
    tempvi = geotiffread([inputVI,'/',files(1).name]);
    tempvi = tempvi(startRow-noCells:startRow+2*noCells-1,...
        startCol-noCells:startCol+2*noCells-1);
    tempvi = single(tempvi);tempvi(tempvi==-3000 | qualChk ~=1) = NaN; tempvi = tempvi*0.0001;
    tempvi(tempvi<0) = NaN;        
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
    
%     imagesc(tempvi); colorbar
    
    vi_fine(:,:,k) = single(tempvi);
    
    k = k+1;
    
end

warning('off','all')
vi_fine_smoothn = smoothn(vi_fine,10^-6, 'robust');

% Linearly interpolating 16-day VI into daily VI
load('dateNumSM.mat'); load('dateNumVI.mat');

x = dateNumsVI; 
xq = dateNumsSM;   
vi_fine_daily = single(NaN*ones(noCells*3,noCells*3,size(xq,1))); % interpolated vi
% noData = [];
for row  = 1:noCells*3
    tic
    disp(num2str(row));
    for col = 1:noCells*3
        v = vi_fine_smoothn(row, col,:); v = v(:);
        tempValue =  interp1(x,v,xq);
%         disp(num2str(sum(~isnan(tempValue))))
%         noData = [noData;sum(~isnan(tempValue))];
        vi_fine_daily(row, col,:) = tempValue;
    end
    toc
end

vi_fine_smoothn_daily = vi_fine_daily(noCells+1:noCells*2,noCells+1:noCells*2,:);    

save_filename = [outputFolder,'/',...
    'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
save(save_filename,'vi_fine_smoothn_daily','-v7.3');

end

% function fun_interpo_FM_VI(RES,VI, indices,all_stn_inform,date_list,outputFolder)
% 
% cellSizeCoarse = 0.25; % in degree
% 
% if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
%     cellSizeFine = 0.002604344781574; % in degree
% elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
%     cellSizeFine = 0.01; % in degree
% end
% 
% cellSizeRatio =cellSizeCoarse/cellSizeFine;
% noCells = round(cellSizeRatio);
% 
% stnidx = indices(1,1);
% 
% ROW_stn = all_stn_inform{stnidx,6};
% startRow= all_stn_inform{stnidx,10};
% 
% COL_stn = all_stn_inform{stnidx,7};
% startCol= all_stn_inform{stnidx,11};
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
% vi_fine = single(NaN*ones(noCells,noCells,size(yyyyDoy_all,1)));
% k = 1;
% for i = 1:size(yyyyDoy_all,1)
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
%     
%     files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*',VI,'*.tif']);
%     tempvi = geotiffread([inputVI,'/',files(1).name]);
%     tempvi = tempvi(startRow:startRow+noCells-1,startCol:startCol+noCells-1);
%     tempvi = single(tempvi);tempvi(tempvi==-3000) = NaN; tempvi = tempvi*0.0001;
%     tempvi(tempvi<0) = NaN;
%     vi_fine(:,:,k) = single(tempvi);
%     
%     k = k+1;
%     
% end
% 
% % Linearly interpolating 16-day VI into daily VI
% load('dateNumSM.mat'); load('dateNumVI.mat');
% x = dateNumsVI; xq = dateNumsSM;
% vi_fine_daily = single(NaN*ones(noCells,noCells,size(xq,1))); % interpolated vi
% for row  = 1:noCells
%     tic
%     disp(num2str(row));
%     for col = 1:noCells
%         v = vi_fine(row, col,:); v = v(:);
%         vi_fine_daily(row, col,:) = interp1(x,v,xq);
%     end
%     toc
% end
% 
% save_filename = [outputFolder,'/',...
%     'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
% save(save_filename,'vi_fine_daily','-v7.3');
% 
% end