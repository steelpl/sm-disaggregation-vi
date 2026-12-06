function fun_interpo_FM_VI(RES,VI, indices,all_stn_inform,date_list,outputFolder)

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
rowStart_region= all_stn_inform{stnidx,10};

COL_stn = all_stn_inform{stnidx,7};
colStart_region= all_stn_inform{stnidx,11};

% (1) Reading fine VI at grid where the station is
startRow = rowStart_region; startCol = colStart_region;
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

vi = single(NaN*ones(noCells,noCells,size(yyyyDoy_all,1)));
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
    
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*',VI,'*.tif']);
    tempvi = geotiffread([inputVI,'/',files(1).name]);
    tempvi = tempvi(startRow:startRow+noCells-1,startCol:startCol+noCells-1);
    tempvi = single(tempvi);tempvi(tempvi==-3000) = NaN; tempvi = tempvi*0.0001;
    vi(:,:,k) = single(tempvi);
    
    k = k+1;
    
end

% Scaling VI 0 to 1
maxVI = max(vi(:)); minVI = min(vi(:));
vi = (vi - minVI)./(maxVI-minVI);

% (2) Linearly interpolating 16-day VI into daily VI
load('dateNumSM.mat'); load('dateNumVI.mat');
x = dateNumsVI; xq = dateNumsSM;
vi_daily = single(NaN*ones(noCells,noCells,size(xq,1))); % interpolated vi
for row  = 1:noCells
    tic
    disp(num2str(row));
    for col = 1:noCells
        v = vi(row, col,:); v = v(:);
        vi_daily(row, col,:) = interp1(x,v,xq);
    end
    toc
end

save_filename = [outputFolder,'/',...
    'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
save(save_filename,'vi_daily','-v7.3');

end