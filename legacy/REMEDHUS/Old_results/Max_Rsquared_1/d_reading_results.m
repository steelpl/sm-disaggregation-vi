% Scriped by : Seokhyeon Kim
% Date : 25-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

minObs = 30;
RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

cellSizeCoarse = 0.25; % in degree    
if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

ROW_start = (90-b)/0.25+1;
ROW_end = (90-a)/0.25;

COL_start = (180+c)/0.25+1;
COL_end = (180+d)/0.25;

% DEM = GRIDobj('MUR_0005.tif'); DEM = DEM.Z;
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(ROW_start:ROW_end, COL_start:COL_end);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(ROW_start:ROW_end, COL_start:COL_end);

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

load('OBSTIME_COA_daily.mat')
data_datenum =[];
for i = 1:size(date_list_selected,1)
    
    tempObstime = obstime_crop(:,:,i);
    tempObstime = nanmean(tempObstime(:));
    data_datenum =[data_datenum;tempObstime];
    
end

nanx = isnan(data_datenum);
t    = 1:numel(data_datenum);
data_datenum(nanx) = interp1(t(~nanx), data_datenum(~nanx), t(nanx));

data_datenum(1:startDate_pro_idx-1,:) = [];

if isnan(data_datenum(end,1)) == 1
    data_datenum(end,1) = data_datenum(end-1,1) + 1;
    
end

load('opt_decay_all.mat')
load('opt_k_all.mat')
load('LP_coarse_all.mat')
load('Rsquared_all.mat')

fullPath = 'NDVI_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
vi_coarse(:,:,1:startDate_pro_idx-1) = [];

fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
sm_coarse(:,:,1:startDate_pro_idx-1) = [];

% fullPath = ['SM_',RES,'_daily_ORI.mat'];
% fullPath =  ['SM_',RES,'_daily_GNE.mat'];
% fullPath = ['SM_',RES,'_daily_GBI.mat']; 
fullPath = ['SM_',RES,'_daily_BOX.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

folderList = dir('INSU_SM');
no_cases = length(folderList) - 2;
fileList = cell(no_cases,1);
for i=1:no_cases
    fileList(i,1) = cellstr(folderList(i+2).name);
    
end

no_cases = length(fileList);
Dataset_all ={};
Networks_all = {};
for i = 1:no_cases
    checkFileName = char(fileList{i,1});
    
    fullPath = ['INSU_SM/',checkFileName];
    load(fullPath); % DataSet
    
    name_stn = VAR.Station{1, 1};
    lat_stn = VAR.Station{1, 2};
    lon_stn = VAR.Station{1, 3};
    ele_stn = VAR.Station{1, 4};
    dth_stn = VAR.Station{1, 5};
        
    ROW_no = ceil((b - lat_stn)/cellSizeCoarse);
    row_no  = ceil((b - lat_stn)/cellSizeTobe);
        
    COL_no = ceil((lon_stn - c)/cellSizeCoarse);
    col_no = ceil((lon_stn - c)/cellSizeTobe);
    
%     Ele_stn = NaN;
%     Ele_stn = DEM(row_no,col_no);
    tc_stn = tc(ROW_no,COL_no);
    wf_stn = wf(ROW_no,COL_no);
    
    sm_insitu_stn = VAR.SOILM;
    
    vi_coarse_stn = vi_coarse(ROW_no,COL_no,:); vi_coarse_stn = vi_coarse_stn(:);
    sm_coarse_stn = sm_coarse(ROW_no,COL_no,:); sm_coarse_stn = sm_coarse_stn(:);
    lst_insitu_stn = VAR.TS; lst_insitu_stn = lst_insitu_stn + 273.15;    
    sm_fine_stn = sm_fine(row_no,col_no,:); sm_fine_stn = sm_fine_stn(:);
    
    opt_decay = opt_decay_all(ROW_no,COL_no);
    opt_k = opt_k_all(ROW_no,COL_no);
    LP_coarse = LP_coarse_all(ROW_no,COL_no);
    Rsquared = Rsquared_all(ROW_no,COL_no);
    
%     [opt_decay,opt_k,LP_coarse,Rsquared,~] = fun_opt_K(10,vi_coarse_stn,sm_coarse_stn,0);   
    
    if isnan(Rsquared) ~= 1 && tc_stn < 10 && wf_stn < 10
                 
        tempDataset = [data_datenum,sm_insitu_stn,sm_coarse_stn,sm_fine_stn,...
            lst_insitu_stn, vi_coarse_stn];
        tempDataset_ori = tempDataset;
        [any_nan_rows, ~] = find(isnan(tempDataset));
        tempDataset(any_nan_rows,2:end) = NaN;
        
        nr_nonnan = sum(~isnan(tempDataset(:,2)));
        
        % Station information        
        formatSpec = '%s';
        Networks = textscan(name_stn, formatSpec,...
            'Delimiter', '_');
        Networks = Networks{1, 1}{1, 1};
        Networks_all = [Networks_all;Networks];        
                
        row_start = (ROW_no-1)*noCells + 1; row_end = ROW_no*noCells;
        col_start = (COL_no-1)*noCells + 1; col_end = COL_no*noCells;
        sm_fine_all = sm_fine(row_start:row_end, col_start:col_end,:);
                
        try
            clay_stn = VAR.SOIL(1,2);
            sand_stn = VAR.SOIL(3,2);
            silt_stn = 100-(clay_stn+sand_stn);
            
            [SC_stn, ~, SCINT_stn] = soil_classification(sand_stn/100, clay_stn/100, 'usda',0);
            
        catch
            clay_stn = NaN;
            sand_stn = NaN;
            silt_stn = NaN;
            SC_stn = NaN;
            SCINT_stn = NaN;
            
        end
        
        stn_inform = {ROW_no,COL_no,...
            name_stn, lat_stn,lon_stn,ele_stn,dth_stn};
                
        temp_sm_insitu = tempDataset(:,2); % 2: In-situ
        temp_sm_coarse = tempDataset(:,3); % 3: Coarse SM
        temp_sm_fine = tempDataset(:,4); % 4: Fine SM
        temp_lst_insitu = tempDataset(:,5); % 5: In-situ lst
        mean_lst_insitu  = nanmean(temp_lst_insitu);
        temp_vi_stn = tempDataset(:,6); % 6: Coarse VI
        mean_vi_coarse  = nanmean(temp_vi_stn);
        
        % Correlation coefficients        
        [corr_coarse_ori,~] = corrcoef(tempDataset_ori(:,2), tempDataset_ori(:,3),'rows','pairwise');
        corr_coarse_ori = corr_coarse_ori(2,1);
        
        [corr_coarse,~] = corrcoef(temp_sm_insitu, temp_sm_coarse,'rows','pairwise');
        corr_coarse = corr_coarse(2,1);
        [corr_fine,~] = corrcoef(temp_sm_insitu, temp_sm_fine,'rows','pairwise');
        corr_fine = corr_fine(2,1);
        
        % RMSE
        RMSE_coarse = sqrt(nanmean((temp_sm_insitu - temp_sm_coarse).^2));
        RMSE_fine = sqrt(nanmean((temp_sm_insitu - temp_sm_fine).^2));
        
        % Bias
        bias_coarse = nanmean(temp_sm_insitu) - nanmean(temp_sm_coarse);
        bias_fine = nanmean(temp_sm_insitu) - nanmean(temp_sm_fine);
        
        % unbiased RMSE
        ubRMSE_coarse = sqrt(RMSE_coarse^2 - (bias_coarse)^2);
        ubRMSE_fine = sqrt(RMSE_fine^2 - (bias_fine)^2);
        
        % data temporal coverage (%)
        sm_coarse_ori = tempDataset_ori(:,3); % 3: Coarse SM
        sm_fine_ori = tempDataset_ori(:,4); % 4: Fine SM
        data_percent = sum(~isnan(sm_fine_ori ))/sum(~isnan(sm_coarse_ori ))*100;
        
        temp = [stn_inform,... % 1 to 7
            nr_nonnan,... % 8
            corr_coarse, corr_fine,... % 9 to 10
            RMSE_coarse, RMSE_fine,... % 11 to 12
            bias_coarse, bias_fine,...% 13 to 14
            ubRMSE_coarse, ubRMSE_fine,... % 15 to 16
            mean_lst_insitu, mean_vi_coarse, opt_k,Rsquared,row_no,col_no,[tc_stn,wf_stn],... % 17 to 23
            tempDataset_ori,...% 24
            nanstd(sm_coarse_ori),nanstd(sm_fine_ori),sm_fine_all,... % 25,26,27
            data_percent,opt_decay,clay_stn,sand_stn,silt_stn,SC_stn,SCINT_stn];  % 28,29,30,31,32,33,34
        
        if nr_nonnan >= minObs && corr_coarse_ori >0
            Dataset_all = [Dataset_all;temp];
            
        end
        
    end
    
    
end

save_filename = ['Results_REMEDHUS_',RES,'.mat'];
save(save_filename,'Dataset_all','-v7.3');% to be edited

%% Coarse vs fine SM (with CORR)

a = 30;

x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)

c = []; % condition
for i = 1:size(Dataset_all,1)
    
    temp_variables1 = Dataset_all{i, 24}(:,5);
    temp_variables2 = Dataset_all{i, 24}(:,6);
    
    cv1 = nanstd(temp_variables1)/nanmean(temp_variables1); % LST
    cv2 = nanstd(temp_variables2)/nanmean(temp_variables2); % VI
    
    c  =[c;nanstd(temp_variables2)];
    
    %             c = [c;cv1/cv2];
    %             temp_variables = Dataset_all{i, 17};
    %
    %             c = [c;temp_variables];
    
end

corrcoef(c,abs(y-x),'rows','pairwise')

figure; whitebg([217/255 217/255 217/255]);

h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,a,c,'filles','o')
hold off

map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
colormap(map)
caxis([0 0.14])
cbar = colorbar;%('Ticks',[0:0.1:0.8]);

ylabel(cbar, 'Temporal std. of NDVI');

set(gca,'xlim',[0 1],'ylim',[0 1]);
set(gca,'Xtick',0:0.2:1.0);
set(gca,'Ytick',0:0.2:1.0);

grid on
axis square

xlabel ('R_{in situ - 25 km SM}');
ylabel ('R_{in situ - 500 m SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/','R_REMEDHUS_', RES];

saveas(gcf,fullPath,'tif');

%% Coarse vs fine SM (with RMSE)

x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,12)); % rmse(in-situ, sm_fine)
% c = cell2mat(Dataset_all(:,21)); % condition
% c = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

h1 = plot([0 1],[0 1],'k-.','linewidth',1);
hold on
scatter(x,y,a,c,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
% h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
hold off

map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
colormap(map)
caxis([0 0.14])
cbar = colorbar;%('Ticks',[0:0.1:0.8]);

ylabel(cbar, 'Temporal std. of NDVI');

set(gca,'xlim',[0 0.5],'ylim',[0 0.5]);
set(gca,'Xtick',0:0.1:0.5);
set(gca,'Ytick',0:0.1:0.5);

grid on
axis square

xlabel ('RMSE_{in situ - 25 km SM}');
ylabel ('RMSE_{in situ - 500 m SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/','RMSE_REMEDHUS'];
saveas(gcf,fullPath,'tif');

%% Coarse vs fine SM (with BIAS)

x = cell2mat(Dataset_all(:,13));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,14)); % bias(in-situ, sm_fine)
% c = cell2mat(Dataset_all(:,21)); % condition
% c = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,a,c,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
% h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
hold off

map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
colormap(map)
caxis([0 0.14])
cbar = colorbar;%('Ticks',[0:0.1:0.8]);

ylabel(cbar, 'Temporal std. of NDVI');

set(gca,'xlim',[-0.3 0.1],'ylim',[-0.3 0.1]);
set(gca,'Xtick',-0.3:0.1:0.1);
set(gca,'Ytick',-0.3:0.1:0.1);

grid on
axis square

xlabel ('Bias_{in situ - 25 km SM}');
ylabel ('Bias_{in situ - 500 m SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/','Bias_REMEDHUS'];
saveas(gcf,fullPath,'tif');

%% Coarse vs fine SM (with ubRMSE)

x = cell2mat(Dataset_all(:,15));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,16)); % bias(in-situ, sm_fine)
% c = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,a,c,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
% h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
hold off

map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
colormap(map)
caxis([0 0.14])
cbar = colorbar;%('Ticks',[0:0.1:0.8]);

ylabel(cbar, 'Temporal std. of NDVI');

set(gca,'xlim',[0 0.2],'ylim',[0 0.2]);
set(gca,'Xtick',0:0.05:0.2);
set(gca,'Ytick',0:0.05:0.2);

grid on
axis square

xlabel ('ubRMSE_{in situ - 25 km SM}');
ylabel ('ubRMSE_{in situ - 500 m SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/','ubRMSE_REMEDHUS'];
saveas(gcf,fullPath,'tif');

%% Location of stations

% load('xq.mat'); load('yq.mat');
load(['Results_REMEDHUS_',RES,'.mat'])

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)
diffR = x - y;

grades_diff = -0.3:0.03:0.3;
colorScheme = cbrewer('div', 'RdBu', 21);

lat=-89.875:0.25:90;
lon=-179.875:0.25:180;
[lon, lat] = meshgrid(lon,lat);
lat = flipud(lat);
latlim = [a b]; lonlim = [c d]; % you can change this latlim and lonlim to define the window you want to show
coast = load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',60,...
    'PLineLocation',30,...
    'MLabelParallel','south')
hold on

h = displaym(POline);
set(h,'color','k')

map_data = NaN*ones(720,1440);

pcolorm(lat,lon,map_data);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',60,'FontSize',8)
plabel('PLabelLocation',30,'FontSize',8)
axis off
axis tight

fsize = 12; msize = 10; lw = 1;
for i=1:size(Dataset_all,1)
    
    % To determine grades
    temp_abs = abs(diffR(i) - grades_diff);
    [~, colorIdx] = min(temp_abs); %index of closest value
    
    %     if diffR(i) - grades_diff(colorIdx) >= 0
    %         colorIdx = colorIdx;
    %     else
    %         colorIdx = colorIdx - 1;
    %     end
    
    h = plotm(double(Dataset_all{i,4}), double(Dataset_all{i,5}),...
        'ko','MarkerSize', msize,'LineWidth',lw);
    
    set(h,'MarkerEdgeColor',colorScheme(colorIdx,:),...
        'MarkerFaceColor',colorScheme(colorIdx,:))
    
end

% plotm(yq, xq,'k')

hold off

colormap(colorScheme)
caxis([-0.3 0.3])
cbar = colorbar('Ticks',[-0.3:0.1:0.3]);
ylabel (cbar,['R_{in situ - 25 km SM}',' - ','R_{in situ - 500 m SM}']);  

set(gca,'fontsize',fsize);
set(findall(gcf,'type','text'),'fontSize',fsize);

fullPath = ['Results_figures/','R_diff_REMEDHUS'];
saveas(gcf,fullPath,'tif');
