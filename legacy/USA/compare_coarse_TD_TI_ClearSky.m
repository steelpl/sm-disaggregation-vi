clear; close all; clc

% Coarse SM
load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
Data_all_coarse_1 = to_get_stCoverage(Dataset_all);
Data_all_coarse_2 = to_get_quantiles(Dataset_all,1);
Data_all_coarse_3 = to_get_quantiles_diff(Dataset_all,1);

% Time-independent NDVI
load('Results_MED_LPRM_NDVI_PRO_1.mat')
Data_all_TI_NDVI_1 = to_get_stCoverage(Dataset_all);
Data_all_TI_NDVI_2 = to_get_quantiles(Dataset_all,0);
Data_all_TI_NDVI_3 = to_get_quantiles_diff(Dataset_all,0);

% Time-independent VTCI (25%)
load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_025_1.mat')
Data_all_TI_VTCI_025_1 = to_get_stCoverage(Dataset_all);
Data_all_TI_VTCI_025_2 = to_get_quantiles(Dataset_all,0);
Data_all_TI_VTCI_025_3 = to_get_quantiles_diff(Dataset_all,0);
    
% Time-independent VTCI (50%)
load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_050_1.mat')
Data_all_TI_VTCI_050_1 = to_get_stCoverage(Dataset_all);
Data_all_TI_VTCI_050_2 = to_get_quantiles(Dataset_all,0);
Data_all_TI_VTCI_050_3 = to_get_quantiles_diff(Dataset_all,0);

% Time-independent VTCI (75%)
load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_075_1.mat')
Data_all_TI_VTCI_075_1 = to_get_stCoverage(Dataset_all);
Data_all_TI_VTCI_075_2 = to_get_quantiles(Dataset_all,0);
Data_all_TI_VTCI_075_3 = to_get_quantiles_diff(Dataset_all,0);

% Time-independent VTCI (100%)
load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_100_1.mat')
Data_all_TI_VTCI_100_1 = to_get_stCoverage(Dataset_all);
Data_all_TI_VTCI_100_2 = to_get_quantiles(Dataset_all,0);
Data_all_TI_VTCI_100_3 = to_get_quantiles_diff(Dataset_all,0);

% Time-independent VTCI (gap-filled)
load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat')
Data_all_TI_VTCI_1 = to_get_stCoverage(Dataset_all);
Data_all_TI_VTCI_2 = to_get_quantiles(Dataset_all,0);
Data_all_TI_VTCI_3 = to_get_quantiles_diff(Dataset_all,0);

% Time-dependent
load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
Data_all_TD_1 = to_get_stCoverage(Dataset_all);
Data_all_TD_2 = to_get_quantiles(Dataset_all,0);
Data_all_TD_3 = to_get_quantiles_diff(Dataset_all,0);

% Tables
Table_1 = [Data_all_coarse_1;...
    Data_all_TI_NDVI_1;...
    Data_all_TI_VTCI_025_1;...
    Data_all_TI_VTCI_050_1;...
    Data_all_TI_VTCI_075_1;...
    Data_all_TI_VTCI_100_1;...
    Data_all_TI_VTCI_1;...
    Data_all_TD_1];
    
Table_2 = [Data_all_coarse_2;...
    Data_all_TI_NDVI_2;...
    Data_all_TI_VTCI_025_2;...
    Data_all_TI_VTCI_050_2;...
    Data_all_TI_VTCI_075_2;...
    Data_all_TI_VTCI_100_2;...
    Data_all_TI_VTCI_2;...
    Data_all_TD_2];

Table_3 = [Data_all_coarse_3;...
    Data_all_TI_NDVI_3;...
    Data_all_TI_VTCI_025_3;...
    Data_all_TI_VTCI_050_3;...
    Data_all_TI_VTCI_075_3;...
    Data_all_TI_VTCI_100_3;...
    Data_all_TI_VTCI_3;...
    Data_all_TD_3];

%% Recession_NDVI

clear; close all; clc

load('TRMM.mat')
precip = p;

% for PA_{NDVI}
% load('LST_MED_neigh_filled_daily_simplest\ROW_64_COL_138.mat') % gap-gilled LST
% load('LST_MED_MYD11A1\ROW_64_COL_138.mat') % raw LST
% load('INSU_SM_TS\SCAN_NorthIssaquena.mat')

load('LST_MED_neigh_filled_daily_simplest\ROW_5_COL_53.mat') % gap-gilled LST
load('LST_MED_MYD11A1\ROW_5_COL_53.mat') % raw LST
load('INSU_SM_TS\SCAN_ConradAgRc.mat')

% % for PA_{VTCI}
% load('LST_MED_neigh_filled_daily_simplest\ROW_39_COL_167.mat') % gap-gilled LST
% load('LST_MED_MYD11A1\ROW_39_COL_167.mat') % raw LST
% load('INSU_SM_TS\SCAN_MollyCaren#1.mat')

stnIdx_toPlot = 119; %'SCAN_ConradAgRc'
% stnIdx_toPlot = 153; %'SCAN_NorthIssaquena'
% stnIdx_toPlot = 55; %'SCAN_MollyCaren#1'

load('Results_MED_LPRM_NDVI_PRO_1.mat') % Time-independent NDVI
% load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat') % Time-independent VTCI (gap-filled)
myResults1_PA = Dataset_all; 
allData_PA = myResults1_PA{stnIdx_toPlot, 25};

% Time-dependent
load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
myResults1_MA = Dataset_all;
allData_MA = myResults1_MA{stnIdx_toPlot, 25};

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);
startDate_TS_idx = find(20130101 == date_list_selected(:,1));

stn_name = Dataset_all{stnIdx_toPlot, 3};
Row_stn = Dataset_all{stnIdx_toPlot, 1};
Col_stn = Dataset_all{stnIdx_toPlot, 2};
lat_stn = Dataset_all{stnIdx_toPlot, 4};
lon_stn = Dataset_all{stnIdx_toPlot, 5};

row_stn = ceil(((49.5-lat_stn)/0.01));
rowStart_region = (Row_stn-1)*25+1;
i_stn = row_stn - rowStart_region+1;

col_stn = ceil(((125+lon_stn)/0.01));
colStart_region = (Col_stn-1)*25+1;
j_stn = col_stn - colStart_region+1;
    
p_stn = precip(Row_stn,Col_stn,:); p_stn = p_stn(:);
p_stn(1:startDate_TS_idx-1) = [];
TS_gapfilled = lst_smoothn(i_stn,j_stn,:); TS_gapfilled = TS_gapfilled(:);
TS_gapfilled(1:startDate_TS_idx-1) = [];
TS_raw = lst(i_stn,j_stn,:); TS_raw = TS_raw(:);
TS_raw(1:startDate_TS_idx-1) = [];

startDate = 20130101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(20130501 == date_list_selected(:,1));
endDate_pro_idx = find(20130831 == date_list_selected(:,1));

Date = allData_PA(:,1); % Date
NDVI = allData_PA(:,6); % NDVI
TS_insitu = VAR.TS; TS_insitu = TS_insitu+273.15;

insitu_sm = allData_PA(:,2); % In situ SM
coarse_sm = allData_PA(:,3); % Coarse SM
PA_sm = allData_PA(:,4); % PA
MA_sm = allData_MA(:,4); % MA

% Partial data
Date_partial = Date(startDate_pro_idx:endDate_pro_idx,1);
NDVI_partial = NDVI(startDate_pro_idx:endDate_pro_idx,1);

TS_insitu_partial = TS_insitu(startDate_pro_idx:endDate_pro_idx,1);
mean_TS_insitu_partial  = nanmean(TS_insitu_partial);
std_TS_insitu_partial  = nanstd(TS_insitu_partial);

TS_gapfilled_partial = TS_gapfilled(startDate_pro_idx:endDate_pro_idx,1);
mean_TS_gapfilled_partial  = nanmean(TS_gapfilled_partial);
std_TS_gapfilled_partial  = nanstd(TS_gapfilled_partial);
TS_gapfilled_partial = (TS_gapfilled_partial - mean_TS_gapfilled_partial).*...
    std_TS_insitu_partial/std_TS_gapfilled_partial + mean_TS_insitu_partial;

TS_raw_partial = TS_raw(startDate_pro_idx:endDate_pro_idx,1);
mean_TS_raw_partial  = nanmean(TS_raw_partial);
std_TS_raw_partial  = nanstd(TS_raw_partial);
TS_raw_partial = (TS_raw_partial - mean_TS_raw_partial).*...
    std_TS_insitu_partial/std_TS_raw_partial + mean_TS_insitu_partial;

p_stn_partial = p_stn(startDate_pro_idx:endDate_pro_idx,1);

insitu_sm_partial = insitu_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_insitu_partial  = nanmean(insitu_sm_partial);
std_insitu_partial  = nanstd(insitu_sm_partial);
% idx=find(~isnan(insitu_sm_partial));
% insitu_sm_partial=interp1(Date_partial(idx),insitu_sm_partial(idx),Date_partial,'linear');

coarse_sm_partial = coarse_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_coarse_partial = nanmean(coarse_sm_partial);
std_coarse_partial = nanstd(coarse_sm_partial);
coarse_sm_partial = (coarse_sm_partial - mean_coarse_partial).*...
    std_insitu_partial/std_coarse_partial + mean_insitu_partial;
% idx=find(~isnan(coarse_sm_partial));
% coarse_sm_partial=interp1(Date_partial(idx),coarse_sm_partial(idx),Date_partial,'linear');

PA_sm_partial = PA_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_PA_sm_partial = nanmean(PA_sm_partial);
std_PA_sm_partial = nanstd(PA_sm_partial);
PA_sm_partial = (PA_sm_partial - mean_PA_sm_partial).*...
    std_insitu_partial/std_PA_sm_partial + mean_insitu_partial;
% idx=find(~isnan(PA_sm_partial));
% PA_sm_partial=interp1(Date_partial(idx),PA_sm_partial(idx),Date_partial,'linear');

MA_sm_partial = MA_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_MA_sm_partial = nanmean(MA_sm_partial);
std_MA_sm_partial = nanstd(MA_sm_partial);
MA_sm_partial = (MA_sm_partial - mean_MA_sm_partial).*...
    std_insitu_partial/std_MA_sm_partial + mean_insitu_partial;
% idx=find(~isnan(MA_sm_partial));
% MA_sm_partial=interp1(Date_partial(idx),MA_sm_partial(idx),Date_partial,'linear');

a = 20;  c = ones(size(insitu_sm_partial));
figure('units','normalized','outerposition',[0 0 1 1]);

subplot(4,1,1:2);
% p_ts1 = scatter(Date_partial,TS_raw_partial,40,c,'filles','d',...
%     'MarkerEdgeColor','b',...
%     'MarkerFaceColor','b');
% hold on
% p_ts2 = plot(Date_partial,TS_gapfilled_partial,'r-','Linewidth',1);
% p_ts21 = plot(Date_partial,TS_gapfilled_partial,'r+','Linewidth',1);
idx = ~isnan(TS_insitu_partial);
p_ts3 = plot(Date_partial(idx),TS_insitu_partial(idx),'r-','Linewidth',1);%,'color',[254/255, 178/255, 76/255]);
% p_ts31 = plot(Date_partial,TS_insitu_partial,'r+','Linewidth',1,'color',[240/255, 59/255, 32/255]);
% hold off

h1 = gca;
set(h1,'YLim',[270 310],...'YTick',288:1:292,...
    'XTick',[],'XTickLabel',[])
hLabel = ylabel(h1,'LST (K)');

yyaxis right
p_ndvi = plot(Date_partial,NDVI_partial,'g-','Linewidth',1);
% hold on
% p_ndvi1 = plot(Date_partial,NDVI_partial,'g+','Linewidth',1);
% hold off
axis tight
h11 = gca;
set(h11,'YLim',[0.1 0.7],'YColor', 'k',...'YTick',0.4:0.1:0.6,...
    'XTick',[],'XTickLabel',[])
hLabel1 = ylabel(h11,'NDVI');
set(hLabel1, 'Color', 'k');

legend([p_ts3,p_ndvi],...   
    'In situ LST',...    
    'NDVI',...    
    'Location','northwest',...
    'Orientation','horizontal');

% legend([p_ts1,p_ts2,p_ts3,p_ndvi],...
%     'MYD11A1 LST',...
%     'Gap-filled LST',...
%     'In situ LST',...    
%     'NDVI',...    
%     'Location','northeast',...
%     'Orientation','horizontal');

subplot(4,1,3:4);
p0 = plot(Date_partial,insitu_sm_partial,'k-','Linewidth',1,'color',[103/255, 169/255, 207/255]);
hold on
% p01 = plot(Date_partial,insitu_sm_partial,'k+','Linewidth',1,'color',[103/255, 169/255, 207/255]);

% idx = ~isnan(coarse_sm_partial);
% p1 = plot(Date_partial(idx),coarse_sm_partial(idx),'k-','Linewidth',0.1);
% p11 = scatter(Date_partial(idx),coarse_sm_partial(idx),a,c(idx),'filles','o',...
%     'MarkerEdgeColor','k',...
%     'MarkerFaceColor','k');

idx = ~isnan(PA_sm_partial);
% p2 = plot(Date_partial(idx),PA_sm_partial(idx),'b-','Linewidth',0.1);
p21 = scatter(Date_partial(idx),PA_sm_partial(idx),a,c(idx),'filles','o',...
    'MarkerEdgeColor','b',...
    'MarkerFaceColor','b');

idx = ~isnan(MA_sm_partial);
% p3 = plot(Date_partial(idx),MA_sm_partial(idx),'r-','Linewidth',0.1);
p31 = scatter(Date_partial(idx),MA_sm_partial(idx),a,c(idx),'filles','o',...
    'MarkerEdgeColor','r',...
    'MarkerFaceColor','r');

hold off
axis tight

legend([p0,p21,p31],...
    'In situ',...    
    'PD_{NDVI}',...
    'MD',...
    'Location','northeast',...
    'Orientation','horizontal');

% legend([p0,p21,p31],...
%     'In situ',...    
%     'PA_{VTCI} (gap-filled)',...
%     'MA',...
%     'Location','northwest',...
%     'Orientation','horizontal');

xData = linspace(Date_partial(1,1), Date_partial(end,1),5);
xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
axis tight

ylabel(['Soil Moisture (','m^3','/','m^3',')']);
ylim([0.0 0.6])

set(findall(gcf,'-property','FontSize'),'FontSize',15)

saveas(gcf,['Results_figures/recession_',stn_name,'_NDVI'],'tif');

%% Recession_VTCI

clear; close all; clc

load('TRMM.mat')
precip = p;

stnIdx_toPlot = 55; %'SCAN_MollyCaren#1'

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat') % Time-independent VTCI (gap-filled)
myResults1_PA = Dataset_all; 
allData_PA = myResults1_PA{stnIdx_toPlot, 25};
allData_PA_fine_SM = myResults1_PA{stnIdx_toPlot, 28};

% Time-dependent
load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
myResults1_MA = Dataset_all;
allData_MA = myResults1_MA{stnIdx_toPlot, 25};
allData_MA_fine_SM = myResults1_MA{stnIdx_toPlot, 28};

stn_name = Dataset_all{stnIdx_toPlot, 3};
Row_stn = Dataset_all{stnIdx_toPlot, 1};
Col_stn = Dataset_all{stnIdx_toPlot, 2};
lat_stn = Dataset_all{stnIdx_toPlot, 4}; 
lon_stn = Dataset_all{stnIdx_toPlot, 5}; lon_stn  =-83.45;

% % for PA_{VTCI}
% load('LPRM_lst_DSC_full.mat'); insituLST = lst;

% load('MODIS_lst_smoothn_simplest.mat') % gap-gilled LST
% load('MODIS_lst_MYD11A1.mat') % raw LST

load(['LST_MED_neigh_filled_daily_simplest\ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat']) % gap-gilled LST
load(['LST_MED_MYD11A1\ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat']) % raw LST
load(['NDVI_MED_smoothn_daily\ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat']) % NDVI
load(['NDVI_VTCI_GRID_MED_daily_simplest\ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat']) % VTCI
load(['INSU_SM_TS\',stn_name,'.mat'])

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);
startDate_TS_idx = find(20130101 == date_list_selected(:,1));

row_stn = ceil(((49.5-lat_stn)/0.01));
rowStart_region = (Row_stn-1)*25+1;
i_stn = row_stn - rowStart_region+1;

col_stn = ceil(((125+lon_stn)/0.01));
colStart_region = (Col_stn-1)*25+1;
j_stn = col_stn - colStart_region+1;
    
p_stn = precip(Row_stn,Col_stn,:); p_stn = p_stn(:);
p_stn(1:startDate_TS_idx-1) = [];

% TS_gapfilled = lst_smoothn(Row_stn,Col_stn,:); TS_gapfilled = TS_gapfilled(:);
% TS_gapfilled(1:startDate_TS_idx-1) = [];
% TS_raw = lst(Row_stn,Col_stn,:); TS_raw = TS_raw(:);
% TS_raw(1:startDate_TS_idx-1) = [];

TS_gapfilled = lst_smoothn(i_stn,j_stn,:); TS_gapfilled = TS_gapfilled(:);
TS_gapfilled(1:startDate_TS_idx-1) = [];
TS_gapfilled_domain = lst_smoothn;
TS_gapfilled_domain(:,:,1:startDate_TS_idx-1) = [];

TS_raw = lst(i_stn,j_stn,:); TS_raw = TS_raw(:);
TS_raw(1:startDate_TS_idx-1) = [];
TS_raw_domain = lst;
TS_raw_domain(:,:,1:startDate_TS_idx-1) = [];

ndvi_stn  =vi_fine_smoothn_daily(i_stn,j_stn,:); ndvi_stn = ndvi_stn(:);
ndvi_stn(1:startDate_TS_idx-1) = [];
ndvi_domain  =vi_fine_smoothn_daily;
ndvi_domain(:,:,1:startDate_TS_idx-1) = [];

ndvi_neigh  =vi_fine_smoothn_daily(i_stn-1:i_stn+1,j_stn-1:j_stn+1,:); 
ndvi_neigh(2,2,:) = NaN;
ndvi_neigh(:,:,1:startDate_TS_idx-1) = [];
ndvi_neigh_all = [];
for i = 1:size(ndvi_neigh,3)
    
    temp_neigh = ndvi_neigh(:,:,i);
    ndvi_neigh_all = [ndvi_neigh_all; nanmean(temp_neigh(:))];
    
end
    

vtci_stn  =vtci(i_stn,j_stn,:); vtci_stn = vtci_stn(:);
vtci_stn(1:startDate_TS_idx-1) = [];
vtci_domain  =vtci;
vtci_domain(:,:,1:startDate_TS_idx-1) = [];

startDate = 20130101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(20151005 == date_list_selected(:,1));
endDate_pro_idx = find(20151030 == date_list_selected(:,1));

Date = allData_PA(:,1); % Date
NDVI = allData_MA(:,6); % NDVI
% TS_insitu = insituLST(Row_stn,Col_stn,:); TS_insitu = TS_insitu(:);
% TS_insitu(1:startDate_TS_idx-1) = [];
TS_insitu = VAR.TS; TS_insitu = TS_insitu+273.15;

insitu_sm = allData_PA(:,2); % In situ SM
coarse_sm = allData_PA(:,3); % Coarse SM
PA_sm = allData_PA_fine_SM(i_stn,j_stn,:); PA_sm = PA_sm(:);% PA
MA_sm = allData_MA_fine_SM(i_stn,j_stn,:); MA_sm = MA_sm(:);% MA

% Partial data
Date_partial = Date(startDate_pro_idx:endDate_pro_idx,1);
NDVI_partial = NDVI(startDate_pro_idx:endDate_pro_idx,1);

TS_insitu_partial = TS_insitu(startDate_pro_idx:endDate_pro_idx,1);
mean_TS_insitu_partial  = nanmean(TS_insitu_partial);
std_TS_insitu_partial  = nanstd(TS_insitu_partial);

TS_gapfilled_partial = TS_gapfilled(startDate_pro_idx:endDate_pro_idx,1);
mean_TS_gapfilled_partial  = nanmean(TS_gapfilled_partial);
std_TS_gapfilled_partial  = nanstd(TS_gapfilled_partial);
TS_gapfilled_partial = (TS_gapfilled_partial - mean_TS_gapfilled_partial).*...
    std_TS_insitu_partial/std_TS_gapfilled_partial + mean_TS_insitu_partial;
TS_gapfilled_domain_partial = TS_gapfilled_domain(:,:,startDate_pro_idx:endDate_pro_idx);

TS_raw_partial = TS_raw(startDate_pro_idx:endDate_pro_idx,1);
mean_TS_raw_partial  = nanmean(TS_raw_partial);
std_TS_raw_partial  = nanstd(TS_raw_partial);
TS_raw_partial = (TS_raw_partial - mean_TS_raw_partial).*...
    std_TS_insitu_partial/std_TS_raw_partial + mean_TS_insitu_partial;
TS_raw_domain_partial = TS_raw_domain(:,:,startDate_pro_idx:endDate_pro_idx);

p_stn_partial = p_stn(startDate_pro_idx:endDate_pro_idx,1);
ndvi_stn_partial = ndvi_stn(startDate_pro_idx:endDate_pro_idx,1);
ndvi_neigh_partial = ndvi_neigh_all(startDate_pro_idx:endDate_pro_idx,1);
ndvi_domain_partial = ndvi_domain(:,:,startDate_pro_idx:endDate_pro_idx);
vtci_stn_partial = vtci_stn(startDate_pro_idx:endDate_pro_idx,1);
vtci_domain_partial = vtci_domain(:,:,startDate_pro_idx:endDate_pro_idx);

insitu_sm_partial = insitu_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_insitu_partial  = nanmean(insitu_sm_partial);
std_insitu_partial  = nanstd(insitu_sm_partial);
% idx=find(~isnan(insitu_sm_partial));
% insitu_sm_partial=interp1(Date_partial(idx),insitu_sm_partial(idx),Date_partial,'linear');

coarse_sm_partial = coarse_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_coarse_partial = nanmean(coarse_sm_partial);
std_coarse_partial = nanstd(coarse_sm_partial);
coarse_sm_partial = (coarse_sm_partial - mean_coarse_partial).*...
    std_insitu_partial/std_coarse_partial + mean_insitu_partial;
% idx=find(~isnan(coarse_sm_partial));
% coarse_sm_partial=interp1(Date_partial(idx),coarse_sm_partial(idx),Date_partial,'linear');

PA_sm_partial = PA_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_PA_sm_partial = nanmean(PA_sm_partial);
std_PA_sm_partial = nanstd(PA_sm_partial);
PA_sm_partial = (PA_sm_partial - mean_PA_sm_partial).*...
    std_insitu_partial/std_PA_sm_partial + mean_insitu_partial;
% idx=find(~isnan(PA_sm_partial));
% PA_sm_partial=interp1(Date_partial(idx),PA_sm_partial(idx),Date_partial,'linear');

MA_sm_partial = MA_sm(startDate_pro_idx:endDate_pro_idx,1);
mean_MA_sm_partial = nanmean(MA_sm_partial);
std_MA_sm_partial = nanstd(MA_sm_partial);
MA_sm_partial = (MA_sm_partial - mean_MA_sm_partial).*...
    std_insitu_partial/std_MA_sm_partial + mean_insitu_partial;
% idx=find(~isnan(MA_sm_partial));
% MA_sm_partial=interp1(Date_partial(idx),MA_sm_partial(idx),Date_partial,'linear');

a = 20;  c = ones(size(insitu_sm_partial));
figure('units','normalized','outerposition',[0 0 1 1]);

subplot(4,1,1:2);
p_ts1 = scatter(Date_partial,TS_raw_partial,40,c,'filles','d',...
    'MarkerEdgeColor','b',...
    'MarkerFaceColor','b');
hold on
p_ts2 = plot(Date_partial,TS_gapfilled_partial,'r-','Linewidth',1,'color',[254/255, 178/255, 76/255]);
p_ts21 = plot(Date_partial,TS_gapfilled_partial,'r+','Linewidth',1,'color',[254/255, 178/255, 76/255]);
% idx = ~isnan(TS_insitu_partial);
% p_ts3 = plot(Date_partial(idx),TS_insitu_partial(idx),'r-','Linewidth',1);
p_ts3 = plot(Date_partial,TS_insitu_partial,'r-','Linewidth',1,'Markersize',10);
hold off

h1 = gca;
set(h1,'YLim',[280 295],'YTick',280:5:295,...
    'XTick',[],'XTickLabel',[])
hLabel = ylabel(h1,'LST (K)');

yyaxis right
p_ndvi = plot(Date_partial,ndvi_stn_partial,'g-','Linewidth',1);%,'color',[44/255, 127/255, 184/255]);
% hold on
% p_NDVI = plot(Date_partial,NDVI_partial,'g-','Linewidth',1);%,'color',[65/255, 182/255, 196/255]);
% % p_ndvi_neigh = plot(Date_partial,ndvi_neigh_partial,'g:','Linewidth',1);%,'color',[37/255, 52/255, 148/255]);
% hold off

Dates = [20151005;20151010;20151015;20151020;20151025;20151030];
xData = [];
for i = 1:size(Dates,1)
    xData = [xData;datenum(num2str(Dates(i,1)),'yyyymmdd')];
end

xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
h = gca;
set(h,'xLim',[xData(1,1) xData(end,1)])

h11 = gca;
set(h11,'YLim',[0.48 0.62],'YColor', 'k','YTick',0.5:0.05:0.6,...
    'XTick',[],'XTickLabel',[])
hLabel1 = ylabel(h11,'NDVI');
set(hLabel1, 'Color', 'k');

legend([p_ts1,p_ts2,p_ts3,p_ndvi],...
    'MYD11A1 LST',...
    'Gap-filled LST',...
    'In situ LST',...    
    'NDVI',...    
    'Location','northeast',...
    'Orientation','horizontal');

subplot(4,1,3:4);
p0 = plot(Date_partial,insitu_sm_partial,'k-','Linewidth',1,'color',[103/255, 169/255, 207/255]);
% plot(Date_partial,vtci_stn_partial,'b-','Linewidth',1);

hold on
% p01 = plot(Date_partial,insitu_sm_partial,'k+','Linewidth',1,'color',[103/255, 169/255, 207/255]);

% idx = ~isnan(coarse_sm_partial);
% p1 = plot(Date_partial(idx),coarse_sm_partial(idx),'k-','Linewidth',0.1);
% p11 = scatter(Date_partial(idx),coarse_sm_partial(idx),a,c(idx),'filles','o',...
%     'MarkerEdgeColor','k',...
%     'MarkerFaceColor','k');

% idx = ~isnan(PA_sm_partial);
% p2 = plot(Date_partial(idx),PA_sm_partial(idx),'b-','Linewidth',0.1);
p21 = scatter(Date_partial,PA_sm_partial,a,c,'filles','o',...
    'MarkerEdgeColor','b',...
    'MarkerFaceColor','b');

% idx = ~isnan(MA_sm_partial);
% p3 = plot(Date_partial(idx),MA_sm_partial(idx),'r-','Linewidth',0.1);
p31 = scatter(Date_partial,MA_sm_partial,a,c,'filles','o',...
    'MarkerEdgeColor','r',...
    'MarkerFaceColor','r');

hold off
axis tight

legend([p0,p21,p31],...
    'In situ',...    
    'PD_{VTCI}',...
    'MD',...
    'Location','northeast',...
    'Orientation','horizontal');

xData = linspace(Date_partial(1,1), Date_partial(end,1),6);
xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
axis tight

ylabel(['Soil Moisture (','m^3','/','m^3',')']);
h12 = gca;
set(h12,'YLim',[0 0.5],'YColor', 'k','YTick',0.1:0.1:0.4);

set(findall(gcf,'-property','FontSize'),'FontSize',15)

saveas(gcf,['Results_figures/recession_',stn_name,'_VTCI'],'tif');

% % Feature-space
% load('VmaxTminT_NDVI_GRID_simplest.mat') %VT
% 
% VT_stn = VT(Row_stn, Col_stn,:); VT_stn = VT_stn(:);
% a_min = VT_stn(1);
% b_min = VT_stn(2);
% a_max = VT_stn(3);
% b_max = VT_stn(4);
% 
% vi_dummy = 0:0.1:1;
% minLST_hat = a_min+b_min*vi_dummy;
% maxLST_hat = a_max+b_max*vi_dummy;
% 
% 
% 
% plot(vi_dummy, minLST_hat, 'b-');
% hold on
% 
% plot(vi_dummy, maxLST_hat, 'r-');
% plot([0,1],[273.15,273.15], 'g-');
% hold off
% 
% xlim([0,1]); ylim([200,320]);
% 
% title(num2str(no_neigh));

%% Boxplotting_delta

clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat') % Coarse SM
Metrics_coarse = to_extract_metrics_delta(Dataset_all,1);

load('Results_MED_LPRM_NDVI_PRO_1.mat') % Time-independent NDVI
Metrics_TI_NDVI = to_extract_metrics_delta(Dataset_all,0);

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_025_1.mat') % Time-independent VTCI (25%)
Metrics_TI_VTCI_025 = to_extract_metrics_delta(Dataset_all,0);    

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_050_1.mat') % Time-independent VTCI (50%)
Metrics_TI_VTCI_050 = to_extract_metrics_delta(Dataset_all,0);

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_075_1.mat') % Time-independent VTCI (75%)
Metrics_TI_VTCI_075 = to_extract_metrics_delta(Dataset_all,0);

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_100_1.mat') % Time-independent VTCI (100%)
Metrics_TI_VTCI_100 = to_extract_metrics_delta(Dataset_all,0);

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat') % Time-independent VTCI (gap-filled)
Metrics_TI_VTCI = to_extract_metrics_delta(Dataset_all,0);

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat') % Time-dependent
Metrics_TD = to_extract_metrics_delta(Dataset_all,0);

[R,RMSE,Bias,ubRMSE] = to_combine_eachMetric(Metrics_coarse,...
    Metrics_TI_NDVI,...
    Metrics_TI_VTCI_025,...
    Metrics_TI_VTCI_050,...
    Metrics_TI_VTCI_075,...
    Metrics_TI_VTCI_100,...
    Metrics_TI_VTCI,...
    Metrics_TD);

R(:,6) = []; R(:,1) = [];
RMSE(:,6) = []; RMSE(:,1) = [];
Bias(:,6) = []; Bias(:,1) = [];
ubRMSE(:,6) = []; ubRMSE(:,1) = [];

xLabel = {'TI_{NDVI}','25%','50%','75%','Gap-filled','TD'};

figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

subplot(2,2,1); 
boxplot(R,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel('Delta R','interpreter','none') 
h=findobj(gca,'tag','Outliers');
delete(h);
set(gca,'ylim',[-0.2, 0.2]);
grid on

subplot(2,2,2); 
boxplot(RMSE,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel(['Delta RMSE (','m^3','/','m^3',')'])
h=findobj(gca,'tag','Outliers');
delete(h); 
set(gca,'ylim',[-0.11, 0.11]);
set(gca,'Ytick',-0.1:0.05:0.1);
grid on

subplot(2,2,3); 
boxplot(Bias,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel(['Delta Bias (','m^3','/','m^3',')'])
h=findobj(gca,'tag','Outliers');
delete(h); 
set(gca,'ylim',[-0.11, 0.11]);
set(gca,'Ytick',-0.1:0.05:0.1);
grid on

subplot(2,2,4); 
boxplot(ubRMSE,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel(['Delta ubRMSE (','m^3','/','m^3',')'])
h=findobj(gca,'tag','Outliers');
delete(h); 
set(gca,'ylim',[-0.06, 0.1]);
set(gca,'Ytick',-0.06:0.02:0.10);
grid on

saveas(gcf,['Results_figures/','all_matrics_Coarse_TD_vs_TI_new_delta'],'tif');

%% Boxplotting - raw

clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat') % Coarse SM
Metrics_coarse = to_extract_metrics(Dataset_all,1);

load('Results_MED_LPRM_NDVI_PRO_1.mat') % Time-independent NDVI
Metrics_TI_NDVI = to_extract_metrics(Dataset_all,0);

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_025_1.mat') % Time-independent VTCI (25%)
Metrics_TI_VTCI_025 = to_extract_metrics(Dataset_all,0);    

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_050_1.mat') % Time-independent VTCI (50%)
Metrics_TI_VTCI_050 = to_extract_metrics(Dataset_all,0);

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_075_1.mat') % Time-independent VTCI (75%)
Metrics_TI_VTCI_075 = to_extract_metrics(Dataset_all,0);

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_100_1.mat') % Time-independent VTCI (100%)
Metrics_TI_VTCI_100 = to_extract_metrics(Dataset_all,0);

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat') % Time-independent VTCI (gap-filled)
Metrics_TI_VTCI = to_extract_metrics(Dataset_all,0);

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat') % Time-dependent
Metrics_TD = to_extract_metrics(Dataset_all,0);

[R,RMSE,Bias,ubRMSE] = to_combine_eachMetric(Metrics_coarse,...
    Metrics_TI_NDVI,...
    Metrics_TI_VTCI_025,...
    Metrics_TI_VTCI_050,...
    Metrics_TI_VTCI_075,...
    Metrics_TI_VTCI_100,...
    Metrics_TI_VTCI,...
    Metrics_TD);

R(:,3:6) = []; 
RMSE(:,3:6) = []; 
Bias(:,3:6) = []; 
ubRMSE(:,3:6) = []; 

% ttest
% R
[h1,~] = ttest(R(:,1),R(:,2));
[h2,~] = ttest(R(:,1),R(:,3));
[h3,~] = ttest(R(:,1),R(:,4));
[h4,~] = ttest(R(:,2),R(:,3));
[h5,~] = ttest(R(:,2),R(:,4));
[h6,~] = ttest(R(:,3),R(:,4));

[h1,h2,h3,h4,h5,h6]

% RMSE
[h1,~] = ttest(RMSE(:,1),RMSE(:,2));
[h2,~] = ttest(RMSE(:,1),RMSE(:,3));
[h3,~] = ttest(RMSE(:,1),RMSE(:,4));
[h4,~] = ttest(RMSE(:,2),RMSE(:,3));
[h5,~] = ttest(RMSE(:,2),RMSE(:,4));
[h6,~] = ttest(RMSE(:,3),RMSE(:,4));

[h1,h2,h3,h4,h5,h6]



xLabel = {'TI_{NDVI}','25%','50%','75%','Gap-filled','TD'};

figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

subplot(2,2,1); 
boxplot(R,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel('R','interpreter','none') 
h=findobj(gca,'tag','Outliers');
delete(h);
grid on
set(gca,'ylim',[-0.1, 1]);
set(gca,'Ytick',0:0.2:0.8);

subplot(2,2,2); 
boxplot(RMSE,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel(['RMSE (','m^3','/','m^3',')'])
h=findobj(gca,'tag','Outliers');
delete(h); 
grid on
set(gca,'ylim',[0, 0.6]);
set(gca,'Ytick',0:0.1:0.5);

subplot(2,2,3); 
boxplot(Bias,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel(['Bias (','m^3','/','m^3',')'])
h=findobj(gca,'tag','Outliers');
delete(h); 
grid on
set(gca,'ylim',[-0.6, 0.2]);
set(gca,'Ytick',-0.5:0.1:0.1);

subplot(2,2,4); 
boxplot(ubRMSE,'width',0.3); 
set(gca,'XTickLabel',xLabel)  
set(gca,'TickLabelInterpreter', 'tex');
ylabel(['ubRMSE (','m^3','/','m^3',')'])
h=findobj(gca,'tag','Outliers');
delete(h); 
grid on
set(gca,'ylim',[0, 0.3]);
set(gca,'Ytick',0:0.1:0.3);

saveas(gcf,['Results_figures/','all_matrics_Coarse_TD_vs_TI_new'],'tif');