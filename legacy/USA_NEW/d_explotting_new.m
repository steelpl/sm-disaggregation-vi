% temporal Rsquared

clear; close all; clc

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

load('LPRM_raw.mat')
load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
load('NDVI_COA_smoothn_daily.mat')

%% Spatial distribution of spatial Rsquared 

smData_all = sm(:,:,startInd_pro:endInd_pro); smData_all  =smData_all/100;
viData_all = ndvi(:,:,startInd_pro:endInd_pro);

Rsquared_spatial = [];
for i = 1:size(smData_all,3)
    tic
    
    temp_smData = smData_all(:,:,i); temp_smData = temp_smData(:);
    temp_viData = viData_all(:,:,i); temp_viData = temp_viData(:);
    
    mdl = fitlm(temp_viData,temp_smData,'Intercept',false);
    Rsquared  = mdl.Rsquared.Ordinary;
    
            
    Rsquared_spatial = [Rsquared_spatial;Rsquared];
    
    toc
    
end

mean_spatialRsqaured = nanmean(Rsquared_spatial(:));
std_spatialRsqaured = nanstd(Rsquared_spatial(:));
quantile_spatialRsqaured = quantile(Rsquared_spatial(:),[0.25 0.50 0.75]);
noData_spatialRsqaured = sum(~isnan(Rsquared_spatial(:)));
noData_spatialRsqaured3 = sum(Rsquared_spatial(:)>0.6);
percent3 = noData_spatialRsqaured3/noData_spatialRsqaured;
SEM_spatialRsqaured = nanstd(Rsquared_spatial(:))/sqrt(noData_spatialRsqaured); % Standard Error
ts_spatialRsqaured = tinv([0.025  0.975],noData_spatialRsqaured-1);      % T-Score
CI_spatialRsqaured = mean_spatialRsqaured + ts_spatialRsqaured*SEM_spatialRsqaured;    % Confidence Intervals

% Histogram of spatialR
h_spatialRsqaured = histogram(Rsquared_spatial(:),100,...
    'EdgeColor','k','FaceColor','k');
hold on
p1 = plot([mean_spatialRsqaured, mean_spatialRsqaured], [0, 16],'r-','Linewidth',2);
% plot([quantile_spatialRsqaured(1,1), quantile_spatialRsqaured(1,1)], [0, 300],'b-')
% plot([quantile_spatialRsqaured(1,2), quantile_spatialRsqaured(1,2)], [0, 300],'b-')
% plot([quantile_spatialRsqaured(1,3), quantile_spatialRsqaured(1,3)], [0, 300],'b-')
hold off

xlabel ('R^{2}');
ylabel ('Number of days');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of ','R^{2}',' (',num2str(round(mean_spatialRsqaured,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

% saveas(gcf,'Results_figures/histogramSpatialRsquared','fig');    
saveas(gcf,'Results_figures/histogramSpatialRsquared','tif');   


%% Spatial distribution of temporal Rsquared 

load('Results_datasets\Rsquared_LPRM_NDVI_whole.mat')

% Spatial map of tempR
Rsquared_all(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = Rsquared_all;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

colorScheme = cbrewer('seq', 'YlGnBu', 30);
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 1])
cbar = colorbar('Ticks',0:0.2:1);
ylabel(cbar,['R^{2}',' (determinant coeff.)'])

msize = 10; lw = 2;
no_stations = length(Dataset_all);
for i=1:no_stations
    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapTemporalRsquared','fig');    
saveas(gcf,'Results_figures/mapTemporalRsquared','tif');    

mean_temporalRsqaured = nanmean(Rsquared_all(:));
std_temporalRsqaured = nanstd(Rsquared_all(:));
quantile_temporalRsqaured = quantile(Rsquared_all(:),[0.25 0.50 0.75]);
noData_temporalRsqaured = sum(~isnan(Rsquared_all(:)));
noData_temporalRsqaured3 = sum(Rsquared_all(:)>0.6);
percent3 = noData_temporalRsqaured3/noData_temporalRsqaured;
SEM_temporalRsqaured = nanstd(Rsquared_all(:))/sqrt(noData_temporalRsqaured); % Standard Error
ts_temporalRsqaured = tinv([0.025  0.975],noData_temporalRsqaured-1);      % T-Score
CI_temporalRsqaured = mean_temporalRsqaured + ts_temporalRsqaured*SEM_temporalRsqaured;    % Confidence Intervals

% Histogram of spatialR
figure;
h_temporalRsqaured = histogram(Rsquared_all(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_temporalRsqaured,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_temporalRsqaured(1,1), quantile_temporalRsqaured(1,1)], [0, 300],'b-')
% plot([quantile_temporalRsqaured(1,2), quantile_temporalRsqaured(1,2)], [0, 300],'b-')
% plot([quantile_temporalRsqaured(1,3), quantile_temporalRsqaured(1,3)], [0, 300],'b-')
hold off

xlabel (['R^{2}',' (Determinant Coefficient)']);
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of R^{2}', '(',num2str(round(mean_temporalRsqaured,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramTemporalRsquared','fig');    
saveas(gcf,'Results_figures/histogramTemporalRsquared','tif');    

%% Multiple histogram

% Histogram of spatialR
h_spatialRsqaured = histogram(Rsquared_spatial(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on

% Histogram of temporalR
h_temporalR = histogram(Rsquared_all(:),100,...
    'EdgeColor','r','FaceColor','r','Normalization','probability');
p1 = plot(mean_spatialRsqaured,0.001,'k+','MarkerSize', 10,'Linewidth',1.5);
p2 = plot(mean_temporalRsqaured,0.001,'kd','MarkerSize', 10,'Linewidth',1.5);
hold off

xlabel ('Spatial / Temporal R^{2}');
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend([h_spatialRsqaured, h_temporalR,p1,p2],...
    'Spatial R^{2}',...
    'Temporal R^{2}',...
    ['Mean of spatial R^{2} (',num2str(round(mean_spatialRsqaured,2)),')'],...
    ['Mean of temporal R^{2} (',num2str(round(mean_temporalRsqaured,2)),')']);

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

% saveas(gcf,'Results_figures/histogramBothRsquared','fig');    
saveas(gcf,'Results_figures/histogramBothRsquared','tif');    


%% Spatial distribution of alpha

load('Results_datasets\alpha_LPRM_NDVI_whole0.mat')

% Spatial map of tempR
alpha_all(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = alpha_all;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = cbrewer('seq', 'Blues', 30);
% colorScheme = flipud(parula(30));
% colormap(colorScheme)
caxis([0 1])
cbar = colorbar('Ticks',0:0.2:1);
ylabel(cbar,['Alpha',' (decay coeff.)'])

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapAlpha','tif');    

mean_spatialAlpha = nanmean(alpha_all(:));
std_spatialAlpha = nanstd(alpha_all(:));
quantile_spatialAlpha = quantile(alpha_all(:),[0.25 0.50 0.75]);
noData_spatialAlpha = sum(~isnan(alpha_all(:)));
noData_spatialAlpha3 = sum(alpha_all(:)>0.6);
percent3 = noData_spatialAlpha3/noData_spatialAlpha;
SEM_spatialAlpha = nanstd(alpha_all(:))/sqrt(noData_spatialAlpha); % Standard Error
ts_spatialAlpha = tinv([0.025  0.975],noData_spatialAlpha-1);      % T-Score
CI_spatialAlpha = mean_spatialAlpha + ts_spatialAlpha*SEM_spatialAlpha;    % Confidence Intervals

% Histogram of spatialR
figure;
h_spatialAlpha = histogram(alpha_all(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_spatialAlpha,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_spatialAlpha(1,1), quantile_spatialAlpha(1,1)], [0, 300],'b-')
% plot([quantile_spatialAlpha(1,2), quantile_spatialAlpha(1,2)], [0, 300],'b-')
% plot([quantile_spatialAlpha(1,3), quantile_spatialAlpha(1,3)], [0, 300],'b-')
hold off

xlabel (['Alpha',' (decay coeff.)']);
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of Alpha', '(',num2str(round(mean_spatialAlpha,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramAlpha','tif');     

%% Spatial distribution of L

load('Results_datasets\L_LPRM_NDVI_whole0.mat')

% Spatial map of tempR
L_all(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = L_all;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = cbrewer('seq', 'Blues', 30);
% colorScheme = flipud(parula(30));
% colormap(colorScheme)
caxis([0 2])
cbar = colorbar('Ticks',0:0.2:2);
ylabel(cbar,['L',' (linear coeff.)'])

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapL','tif');    

mean_spatialL = nanmean(L_all(:));
std_spatialL = nanstd(L_all(:));
quantile_spatialL = quantile(L_all(:),[0.25 0.50 0.75]);
noData_spatialL = sum(~isnan(L_all(:)));
noData_spatialL3 = sum(L_all(:)>0.6);
percent3 = noData_spatialL3/noData_spatialL;
SEM_spatialL = nanstd(L_all(:))/sqrt(noData_spatialL); % Standard Error
ts_spatialL = tinv([0.025  0.975],noData_spatialL-1);      % T-Score
CI_spatialL = mean_spatialL + ts_spatialL*SEM_spatialL;    % Confidence Intervals

% Histogram
figure;
h_spatialL = histogram(L_all(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_spatialL,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_spatialL(1,1), quantile_spatialL(1,1)], [0, 300],'b-')
% plot([quantile_spatialL(1,2), quantile_spatialL(1,2)], [0, 300],'b-')
% plot([quantile_spatialL(1,3), quantile_spatialL(1,3)], [0, 300],'b-')
hold off

xlabel (['L',' (linear coeff.)']);
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of L', '(',num2str(round(mean_spatialL,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramL','tif');    

%% Spatial distribution of clay

load('HWSD_clay_COA.mat'); clay_COA = clay_COA(163:263,221:453);

% Spatial map of tempR
clay_COA(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = clay_COA;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = cbrewer('seq', 'Blues', 30);
% colorScheme = flipud(parula(30));
% colormap(colorScheme)
caxis([0 100])
cbar = colorbar('Ticks',0:10:100);
ylabel(cbar,['Clay',' (%)'])

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapClay','tif');    

mean_spatialClay = nanmean(clay_COA(:));
std_spatialClay = nanstd(clay_COA(:));
quantile_spatialClay = quantile(clay_COA(:),[0.25 0.50 0.75]);
noData_spatialClay = sum(~isnan(clay_COA(:)));
noData_spatialClay3 = sum(clay_COA(:)>0.6);
percent3 = noData_spatialClay3/noData_spatialClay;
SEM_spatialClay = nanstd(clay_COA(:))/sqrt(noData_spatialClay); % Standard Error
ts_spatialClay = tinv([0.025  0.975],noData_spatialClay-1);      % T-Score
CI_spatialClay = mean_spatialClay + ts_spatialClay*SEM_spatialClay;    % Confidence Intervals

% Histogram
figure;
h_spatialClay = histogram(clay_COA(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_spatialClay,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_spatialClay(1,1), quantile_spatialClay(1,1)], [0, 300],'b-')
% plot([quantile_spatialClay(1,2), quantile_spatialClay(1,2)], [0, 300],'b-')
% plot([quantile_spatialClay(1,3), quantile_spatialClay(1,3)], [0, 300],'b-')
hold off

xlabel (['Clay',' (%)']);
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of clay', '(',num2str(round(mean_spatialClay,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramClay','tif');    

%% Spatial distribution of clay

load('HWSD_sand_COA.mat'); sand_COA = sand_COA(163:263,221:453);

% Spatial map of tempR
sand_COA(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = sand_COA;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = cbrewer('seq', 'Blues', 30);
% colorScheme = flipud(parula(30));
% colormap(colorScheme)
caxis([0 100])
cbar = colorbar('Ticks',0:10:100);
ylabel(cbar,['Sand',' (%)'])

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapSand','tif');    

mean_spatialSand = nanmean(sand_COA(:));
std_spatialSand = nanstd(sand_COA(:));
quantile_spatialSand = quantile(sand_COA(:),[0.25 0.50 0.75]);
noData_spatialSand = sum(~isnan(sand_COA(:)));
noData_spatialSand3 = sum(sand_COA(:)>0.6);
percent3 = noData_spatialSand3/noData_spatialSand;
SEM_spatialSand = nanstd(sand_COA(:))/sqrt(noData_spatialSand); % Standard Error
ts_spatialSand = tinv([0.025  0.975],noData_spatialSand-1);      % T-Score
CI_spatialSand = mean_spatialSand + ts_spatialSand*SEM_spatialSand;    % Confidence Intervals

% Histogram
figure;
h_spatialSand = histogram(sand_COA(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_spatialSand,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_spatialSand(1,1), quantile_spatialSand(1,1)], [0, 300],'b-')
% plot([quantile_spatialSand(1,2), quantile_spatialSand(1,2)], [0, 300],'b-')
% plot([quantile_spatialSand(1,3), quantile_spatialSand(1,3)], [0, 300],'b-')
hold off

xlabel (['SAnd',' (%)']);
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of clay', '(',num2str(round(mean_spatialSand,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramSand','tif');    

%% Spatial distribution of LST

load('ERA_st.mat'); st = nanmean(st,3);

% Spatial map of tempR
st(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = st;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = cbrewer('seq', 'Blues', 30);
% colorScheme = flipud(parula(30));
% colormap(colorScheme)
caxis([270 300])
cbar = colorbar('Ticks',270:5:300);
ylabel(cbar,['Mean LST',' (K)'])

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapLST','tif');    

mean_spatialLST = nanmean(st(:));
std_spatialLST = nanstd(st(:));
quantile_spatialLST = quantile(st(:),[0.25 0.50 0.75]);
noData_spatialLST = sum(~isnan(st(:)));
noData_spatialLST3 = sum(st(:)>0.6);
percent3 = noData_spatialLST3/noData_spatialLST;
SEM_spatialLST = nanstd(st(:))/sqrt(noData_spatialLST); % Standard Error
ts_spatialLST = tinv([0.025  0.975],noData_spatialLST-1);      % T-Score
CI_spatialLST = mean_spatialLST + ts_spatialLST*SEM_spatialLST;    % Confidence Intervals

% Histogram
figure;
h_spatialLST = histogram(st(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_spatialLST,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_spatialLST(1,1), quantile_spatialLST(1,1)], [0, 300],'b-')
% plot([quantile_spatialLST(1,2), quantile_spatialLST(1,2)], [0, 300],'b-')
% plot([quantile_spatialLST(1,3), quantile_spatialLST(1,3)], [0, 300],'b-')
hold off

xlabel (['LST',' (K)']);
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of LST', '(',num2str(round(mean_spatialLST,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramLST','tif');    

%% Spatial distribution of NDVI

load('NDVI_COA_smoothn_daily.mat'); 
ndvi_mean = nanmean(ndvi,3);
ndvi_std = nanstd(ndvi,[],3);

ndvi = ndvi_std./ndvi_mean;

% Spatial map of tempR
ndvi(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = ndvi;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = cbrewer('seq', 'Blues', 30);
% colorScheme = flipud(parula(30));
% colormap(colorScheme)
caxis([0 1])
cbar = colorbar('Ticks',0:0.1:1);
ylabel(cbar,'Coefficient of Variation')

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapNDVI_CV','tif');    

mean_spatialNDVI = nanmean(ndvi(:));
std_spatialNDVI = nanstd(ndvi(:));
quantile_spatialNDVI = quantile(ndvi(:),[0.25 0.50 0.75]);
noData_spatialNDVI = sum(~isnan(ndvi(:)));
noData_spatialNDVI3 = sum(ndvi(:)>0.6);
percent3 = noData_spatialNDVI3/noData_spatialNDVI;
SEM_spatialNDVI = nanstd(ndvi(:))/sqrt(noData_spatialNDVI); % Standard Error
ts_spatialNDVI = tinv([0.025  0.975],noData_spatialNDVI-1);      % T-Score
CI_spatialNDVI = mean_spatialNDVI + ts_spatialNDVI*SEM_spatialNDVI;    % Confidence Intervals

% Histogram
figure;
h_spatialNDVI = histogram(ndvi(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_spatialNDVI,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_spatialNDVI(1,1), quantile_spatialNDVI(1,1)], [0, 300],'b-')
% plot([quantile_spatialNDVI(1,2), quantile_spatialNDVI(1,2)], [0, 300],'b-')
% plot([quantile_spatialNDVI(1,3), quantile_spatialNDVI(1,3)], [0, 300],'b-')
hold off

xlabel ('Mean NDVI');
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of NDVI', '(',num2str(round(mean_spatialNDVI,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramNDVI','tif');    

%% Spatial distribution of SM

load('LPRM_raw.mat'); sm = nanmean(sm,3); sm  =sm/100;

% Spatial map of tempR
sm(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = sm;

lat = -89.875:0.25:90;
lon = -179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = cbrewer('seq', 'Blues', 30);
% colorScheme = flipud(parula(30));
% colormap(colorScheme)
caxis([0 1])
cbar = colorbar('Ticks',0:0.1:1);
ylabel(cbar,'Mean SM')

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/mapSM','tif');    

mean_spatialSM= nanmean(sm(:));
std_spatialSM= nanstd(sm(:));
quantile_spatialSM= quantile(sm(:),[0.25 0.50 0.75]);
noData_spatialSM= sum(~isnan(sm(:)));
noData_spatialNDVI3 = sum(sm(:)>0.6);
percent3 = noData_spatialNDVI3/noData_spatialNDVI;
SEM_spatialSM= nanstd(sm(:))/sqrt(noData_spatialNDVI); % Standard Error
ts_spatialSM= tinv([0.025  0.975],noData_spatialNDVI-1);      % T-Score
CI_spatialSM= mean_spatialSM+ ts_spatialNDVI*SEM_spatialNDVI;    % Confidence Intervals

% Histogram
figure;
h_spatialSM= histogram(sm(:),100,...
    'EdgeColor','b','FaceColor','b','Normalization','probability');
hold on
p1 = plot(mean_spatialNDVI,0.002,'r+','MarkerSize', 15,'Linewidth',2);
% plot([quantile_spatialNDVI(1,1), quantile_spatialNDVI(1,1)], [0, 300],'b-')
% plot([quantile_spatialNDVI(1,2), quantile_spatialNDVI(1,2)], [0, 300],'b-')
% plot([quantile_spatialNDVI(1,3), quantile_spatialNDVI(1,3)], [0, 300],'b-')
hold off

xlabel ('Mean SM');
ylabel ('Probability');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)

hleg = legend(p1,['Mean of SM', '(',num2str(round(mean_spatialNDVI,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramSM','tif');    

%% Correlation b/w 

matrix_all = [alpha_all(:),clay_COA(:),sand_COA(:),st(:),ndvi(:),L_all(:),sm(:)];
R_mtx = corrcoef(matrix_all,'rows','pairwise');


%% Location map

load('global_1km_dem.mat')
DEM = imresize(A_1km,1/25);
DEM = DEM(163:263,221:453);

load('coastline_map.mat'); 

globalMap = imresize(A_1km,1/25);
globalMap = single(globalMap);
globalMap(coastline_map == 0) = NaN;

lat=-89.875:0.25:90;
lon=-179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',-180:10:180,...
    'PLineLocation',-90:10:90,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 60);
colorScheme = flipud(colorScheme);
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 3000])
cbar = colorbar('Ticks',0:500:3000,'location','southoutside');
ylabel(cbar,'Elevation (m)')

msize = 8; lw = 1.5;
for i = 1:size(Dataset_all,1)
    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/StationLocation','fig');    
saveas(gcf,'Results_figures/StationLocation','tif');    



%% Sample location map with DEM

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')

% stnIdx = [76,156,45,26]; stnIdx = stnIdx'; % high variability
stnIdx_low = [178,150,164,188]; stnIdx_low = stnIdx_low'; % low variability

load('global_1km_dem.mat')
DEM = imresize(A_1km,1/25);
DEM = DEM(163:263,221:453);

load('coastline_map.mat'); 

globalMap = imresize(A_1km,1/25);
globalMap = single(globalMap);
globalMap(coastline_map == 0) = NaN;

lat=-89.875:0.25:90;
lon=-179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',-180:10:180,...
    'PLineLocation',-90:10:90,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 60);
colorScheme = flipud(colorScheme);
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 3000])
cbar = colorbar('Ticks',0:500:3000,'location','eastoutside');
ylabel(cbar,'Elevation (m)')

msize = 10; lw = 1.5;
for i = 1:size(stnIdx_low,1)
    
    plotm(double(Dataset_all{stnIdx_low(i,1), 4}),  double(Dataset_all{stnIdx_low(i,1), 5}),...
        'ys','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',18);
set(findall(gcf,'-property','FontSize'),'FontSize',18)
set(cbar,'fontsize',18);

% saveas(gcf,'Results_figures/SmapleLocation','fig');    
saveas(gcf,'Results_figures/SmapleLocation','tif');    

%% Sample location map with NDVI

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')

var_sorting = [];
for i =1:size(Dataset_all,1)
    
    no_data = Dataset_all{i, 8};
    temp_fineSM = Dataset_all{i, 28};
    temp_fineSM = nanmean(temp_fineSM,3);
    
    std_fineSM = nanstd(temp_fineSM(:));
    
    var_sorting = [var_sorting;i,no_data,std_fineSM];
    
end

no_data = var_sorting(:,2);
var_sorting((no_data<100),:) = [];

var_sorting = sortrows(var_sorting,-3);

stnIdx_high = var_sorting(1:3,1); % high variability
stnIdx_low = var_sorting(end-2:end,1); stnIdx_low = flipud(stnIdx_low);% low variability

load('NDVI_COA_smoothn_daily.mat'); 
ndvi_mean = nanmean(ndvi,3);
ndvi_std = nanstd(ndvi,[],3);

ndvi = ndvi_mean;
% ndvi = ndvi_std./ndvi_mean;
load('coastline_map.mat'); 

globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = ndvi;

lat=-89.875:0.25:90;
lon=-179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',-180:10:180,...
    'PLineLocation',-90:10:90,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

% colorScheme = flipud(parula(30));
colorScheme = cbrewer('div', 'RdYlGn', 30);
colormap(colorScheme)
% caxis([0 0.3])
% cbar = colorbar('Ticks',0:0.1:0.3,'location','southoutside');
% ylabel(cbar,'Std NDVI')
caxis([0 1])
cbar = colorbar('Ticks',0:0.2:1,'location','eastoutside');
ylabel(cbar,'mean NDVI')

msize = 10; lw = 2;
for i = 1:size(stnIdx_high,1)
    
    plotm(double(Dataset_all{stnIdx_high(i,1), 4}),  double(Dataset_all{stnIdx_high(i,1), 5}),...
        'rd','MarkerSize', msize,'LineWidth',lw);       

end

for i = 1:size(stnIdx_low,1)
    
    plotm(double(Dataset_all{stnIdx_low(i,1), 4}),  double(Dataset_all{stnIdx_low(i,1), 5}),...
        'g+','MarkerSize', msize,'LineWidth',lw);       

end

temp_idx = 141;
plotm(double(Dataset_all{temp_idx, 4}),  double(Dataset_all{temp_idx, 5}),...
    'ks','MarkerSize', msize,'LineWidth',lw);

% temp_idx = 163;
% plotm(double(Dataset_all{temp_idx, 4}),  double(Dataset_all{temp_idx, 5}),...
%     'ks','MarkerSize', msize,'LineWidth',lw);

hold off

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',16)
set(cbar,'fontsize',16);

% saveas(gcf,'Results_figures/SmapleLocation','fig');    
saveas(gcf,'Results_figures/SmapleLocation_NDVI','tif');    

%% Sample mean SM map

clear; close all; clc

cellSizeFine = 0.01; % in degree
cellSizeRatio =0.25/cellSizeFine;
noCells = round(cellSizeRatio);

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')

var_sorting = [];
for i =1:size(Dataset_all,1)
    
    no_data = Dataset_all{i, 8};
    temp_fineSM = Dataset_all{i, 28};
    temp_fineSM = nanmean(temp_fineSM,3);
    
    std_fineSM = nanstd(temp_fineSM(:));
    
    var_sorting = [var_sorting;i,no_data,std_fineSM];
    
end

no_data = var_sorting(:,2);
var_sorting((no_data<100),:) = [];

var_sorting = sortrows(var_sorting,-3);

stnIdx_high = var_sorting(1:4,1); % high variability
stnIdx_low = var_sorting(end-3:end,1); stnIdx_low = flipud(stnIdx_low);% low variability

stnIdx_toPlot = [163;164];%stnIdx_high(1); 

meanFineSM = nanmean(Dataset_all{stnIdx_toPlot(1,1), 28},3);
lat_stn = Dataset_all{stnIdx_toPlot(1,1), 4}; lat_stn = double(lat_stn);
row_stn = ceil(((49.5-lat_stn)/cellSizeFine));
r_start = ceil(cellSizeRatio*floor(row_stn/cellSizeRatio))+1;

lon_stn = Dataset_all{stnIdx_toPlot(1,1), 5}; lon_stn = double(lon_stn);
col_stn = ceil(((125+lon_stn)/cellSizeFine));
c_start = ceil(cellSizeRatio*floor(col_stn/cellSizeRatio))+1;

globalMap = single(NaN*ones(2525,5825));
globalMap(r_start:r_start+noCells-1,c_start:c_start+noCells-1) = meanFineSM;

lat = 24.25:0.01:49.50;
lon = -125:0.01:-66.75;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[round(lat_stn)-1 round(lat_stn)+1]; lonlim=[round(lon_stn)-1 round(lon_stn)+1]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',10,...
    'PLineLocation',10,...    
    'MLabelParallel','south','Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',round(lon_stn)-1:1:round(lon_stn)+1,'FontSize',8)
plabel('PLabelLocation',round(lat_stn)-1:1:round(lat_stn)+1,'FontSize',8)
axis off
axis tight
axis square

% colorScheme = flipud(parula(20));
colorScheme = cbrewer('div','RdYlBu',20);
colormap(colorScheme)
% caxis([0.62 0.74])
caxis([0.42 0.52])
cbar = colorbar;%('Ticks',0.44:0.005:0.465);
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

% msize = 20; lw = 2;
% for i = 1:size(stnIdx_toPlot,1)
%     
%     plotm(double(Dataset_all{stnIdx_toPlot(i,1), 4}),  double(Dataset_all{stnIdx_toPlot(i,1), 5}),...
%         'gs','MarkerSize', msize,'LineWidth',lw);
% %         'MarkerEdgeColor','w','MarkerFaceColor','w');       
% 
% end

msize = 40; lw = 2;
for i = 1:size(stnIdx_toPlot,1)
    
    plotm(double(Dataset_all{stnIdx_toPlot(i,1), 4}),  double(Dataset_all{stnIdx_toPlot(i,1), 5}),...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',20)
set(cbar,'fontsize',15);

% saveas(gcf,'Results_figures/SampleAvgSM','fig');    
saveas(gcf,['Results_figures/SampleAvgSM_',num2str(stnIdx_toPlot(1))],'tif');    

%% Time series of sample locations

clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
load('TRMM.mat')
precip = p;

var_sorting = [];
for i =1:size(Dataset_all,1)
    
    no_data = Dataset_all{i, 8};
    temp_fineSM = Dataset_all{i, 28};
    temp_fineSM = nanmean(temp_fineSM,3);
    
    std_fineSM = nanstd(temp_fineSM(:));
    
    var_sorting = [var_sorting;i,no_data,std_fineSM];
    
end

no_data = var_sorting(:,2);
var_sorting((no_data<100),:) = [];

var_sorting = sortrows(var_sorting,-3);

stnIdx_toPlot = [141;142];
% stnIdx_toPlot = [163;164];
% stnIdx_toPlot = [93;94];

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_IDX = find(20130101 == date_list_selected(:,1));

a = 10;
stn_name_1 = Dataset_all{stnIdx_toPlot(1,1), 3};
stn_name_2 = Dataset_all{stnIdx_toPlot(2,1), 3};
Row_stn = Dataset_all{stnIdx_toPlot(1,1), 1};
Col_stn = Dataset_all{stnIdx_toPlot(1,1), 2};

p_stn = precip(Row_stn,Col_stn,:); p_stn = p_stn(:);
p_stn(1:startDate_IDX-1) = [];

allData_1 = Dataset_all{stnIdx_toPlot(1,1), 25};
allData_2 = Dataset_all{stnIdx_toPlot(2,1), 25};

Date = allData_1(:,1);

insitu_sm_1 = allData_1(:,2);
mean_insitu_1 = nanmean(insitu_sm_1);
std_insitu_1 = nanstd(insitu_sm_1);

insitu_sm_2 = allData_2(:,2);
mean_insitu_2 = nanmean(insitu_sm_2);
std_insitu_2 = nanstd(insitu_sm_2);

coarse_sm = allData_1(:,3);
mean_coarse = nanmean(coarse_sm);
std_coarse = nanstd(coarse_sm);
corr_coarse_1 = round(Dataset_all{stnIdx_toPlot(1,1), 9},2);
corr_coarse_2 = round(Dataset_all{stnIdx_toPlot(2,1), 9},2);
RMSE_coarse_1 = round(Dataset_all{stnIdx_toPlot(1,1), 11},2);
RMSE_coarse_2 = round(Dataset_all{stnIdx_toPlot(2,1), 11},2);

fine_sm_1 = allData_1(:,4);
mean_fine_1 = nanmean(fine_sm_1);
std_fine_1 = nanstd(fine_sm_1);
corr_fine_1 = round(Dataset_all{stnIdx_toPlot(1,1), 10},2);
RMSE_fine_1 = round(Dataset_all{stnIdx_toPlot(1,1), 12},2);

fine_sm_2 = allData_2(:,4);
mean_fine_2 = nanmean(fine_sm_2);
std_fine_2 = nanstd(fine_sm_2);
corr_fine_2 = round(Dataset_all{stnIdx_toPlot(2,1), 10},2);
RMSE_fine_2 = round(Dataset_all{stnIdx_toPlot(2,1), 12},2);

% Partial data
startDate = 20130101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro_idx = find(20131122 == date_list_selected(:,1));
endDate_pro_idx = find(20140228 == date_list_selected(:,1));

Date_partial = Date(startDate_pro_idx:endDate_pro_idx,1);
p_stn_partial = p_stn(startDate_pro_idx:endDate_pro_idx,1);
insitu_sm_1_partial = insitu_sm_1(startDate_pro_idx:endDate_pro_idx,1);
insitu_sm_2_partial = insitu_sm_2(startDate_pro_idx:endDate_pro_idx,1);
coarse_sm_partial = coarse_sm(startDate_pro_idx:endDate_pro_idx,1);
fine_sm_1_partial = fine_sm_1(startDate_pro_idx:endDate_pro_idx,1);
fine_sm_2_partial = fine_sm_2(startDate_pro_idx:endDate_pro_idx,1);


figure('units','normalized','outerposition',[0 0 1 1]);

subplot(4,1,1);
p = bar(Date_partial,p_stn_partial,0.1,'b');
axis tight
h1 = gca;
set(h1,'YLim',[0 100],'YTick',0:50:100,...
    'XTick',[],'XTickLabel',[],'Ydir','reverse')
ylabel(h1,'P (mm)');

subplot(4,1,3:4);
% idx = ~isnan(fine_sm_1);
% p1 = plot(Date(idx),coarse_sm(idx),'k-','Linewidth',0.1);
p1 = scatter(Date_partial,coarse_sm_partial,a,ones(size(coarse_sm_partial)),'filles','o',...
    'MarkerEdgeColor',[150/255, 150/255, 150/255],...
    'MarkerFaceColor',[150/255, 150/255, 150/255]); % plot(Date,coarse_sm,'b+','Linewidth',0.1);
hold on

idx = ~isnan(fine_sm_1_partial);
p2 = plot(Date_partial(idx),fine_sm_1_partial(idx),'r-','Linewidth',0.1);
% p21 = scatter(Date,fine_sm_1,a,c,'filles','d',...
%     'MarkerEdgeColor','r',...
%     'MarkerFaceColor','r'); %plot(Date,fine_sm,'r*','Linewidth',0.1);

idx = ~isnan(fine_sm_2_partial);
p3 = plot(Date_partial(idx),fine_sm_2_partial(idx),'b-','Linewidth',0.1);
% p31 = scatter(Date,fine_sm_2,a,c,'filles','d',...
%     'MarkerEdgeColor','b',...
%     'MarkerFaceColor','b'); %plot(Date,fine_sm,'r*','Linewidth',0.1);

hold off

%         subplot(4,1,3:4);
%         p1 = plot(Date(~isnan(coarse_sm)),coarse_sm(~isnan(coarse_sm)),'b--','Linewidth',0.1);
%         hold on
%         p2 = plot(Date(~isnan(fine_sm)),fine_sm(~isnan(fine_sm)),'r-','Linewidth',0.5);
%         hold off

hleg2 = legend([p1,p2,p3],...
    'Coarse SM',...%'Coarse SM',...
    stn_name_1,...%'Fine SM',...
    stn_name_2,...%'Fine SM',...
    'Location','northeast',...
    'Orientation','horizontal');

set(hleg2,'Interpreter','none')
axis tight
Dates = [20131201;20140101;20140201;20140228];
xData = [];
for i = 1:size(Dates,1)
    xData = [xData;datenum(num2str(Dates(i,1)),'yyyymmdd')];
end
% xData = linspace(Date_partial(1,1), Date_partial(end,1),5);

xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
h = gca;
set(h,'xLim',[Date_partial(1,1) Date_partial(end,1)])

ylabel(['Soil Moisture (','m^3','/','m^3',')']);

set(h,'YLim',[-0.1 1.4],'YColor', 'k','YTick',0:0.2:1)
set(findall(gcf,'-property','FontSize'),'FontSize',14)

saveas(gcf,['Results_figures/',stn_name_1],'tif');

%% Time series of sample locations

clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
load('TRMM.mat')
precip = p;

var_sorting = [];
for i =1:size(Dataset_all,1)
    
    no_data = Dataset_all{i, 8};
    temp_fineSM = Dataset_all{i, 28};
    temp_fineSM = nanmean(temp_fineSM,3);
    
    std_fineSM = nanstd(temp_fineSM(:));
    
    var_sorting = [var_sorting;i,no_data,std_fineSM];
    
end

no_data = var_sorting(:,2);
var_sorting((no_data<100),:) = [];

var_sorting = sortrows(var_sorting,-3);

stnIdx_high = var_sorting(1:4,1); % high variability
stnIdx_low = var_sorting(end-3:end,1); stnIdx_low = flipud(stnIdx_low);% low variability

stnIdx_toPlot = [148;149];
% stnIdx_toPlot = stnIdx_high;

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(20130101 == date_list_selected(:,1));
endDate_pro_idx = find(20151231 == date_list_selected(:,1));

a = 10;
mean_insituSM = [];
for i = 1:size(stnIdx_toPlot,1)
    
    stn_name = Dataset_all{stnIdx_toPlot(i,1), 3};
    
    Row_stn = Dataset_all{stnIdx_toPlot(i,1), 1};
    Col_stn = Dataset_all{stnIdx_toPlot(i,1), 2};
    
    p_stn = precip(Row_stn,Col_stn,:); p_stn = p_stn(:);
    p_stn(1:startDate_pro_idx-1) = [];
    
    allData_1 = Dataset_all{stnIdx_toPlot(i,1), 25};
    Date = allData_1(:,1);
    
    insitu_sm_1 = allData_1(:,2);
    mean_insitu_1 = nanmean(insitu_sm_1);
    std_insitu_1 = nanstd(insitu_sm_1);
    
    mean_insituSM = [mean_insituSM; nanmean(insitu_sm_1)];
    
    coarse_sm = allData_1(:,3);
    mean_coarse = nanmean(coarse_sm);
    std_coarse = nanstd(coarse_sm);
    coarse_sm = (coarse_sm - mean_coarse).*std_insitu_1/std_coarse + mean_insitu_1;
    
    corr_coarse = round(Dataset_all{stnIdx_toPlot(i,1), 9},2);
%     idx=find(~isnan(coarse_sm));
%     coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
    
    fine_sm = allData_1(:,4);
    mean_fine = nanmean(fine_sm);
    std_fine = nanstd(fine_sm);
    fine_sm = (fine_sm - mean_fine).*std_insitu_1/std_fine + mean_insitu_1;
    
    corr_fine = round(Dataset_all{stnIdx_toPlot(i,1), 10},2);
%     idx=find(~isnan(fine_sm));
%     fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');
    
    c = ones(size(fine_sm));
    
    figure('units','normalized','outerposition',[0 0 1 1]);
    subplot(4,1,1);
    p = bar(Date,p_stn,2,'b');
    axis tight
    h1 = gca;
    set(h1,'YLim',[0 100],'YTick',0:50:100,...
        'XTick',[],'XTickLabel',[],'Ydir','reverse')
    ylabel(h1,'P (mm)');
    
    subplot(4,1,3:4);
    p1 = scatter(Date,coarse_sm,a,c,'filles','o',...
        'MarkerEdgeColor',[103/255, 169/255, 207/255],...
        'MarkerFaceColor',[103/255, 169/255, 207/255]);    % plot(Date,coarse_sm,'b+','Linewidth',0.1);
    hold on
    p2 = scatter(Date,fine_sm,a,c,'filles','d',...
        'MarkerEdgeColor',[239/255, 138/255, 98/255],...
        'MarkerFaceColor',[239/255, 138/255, 98/255]); %plot(Date,fine_sm,'r*','Linewidth',0.1);
    p3 = plot(Date,insitu_sm_1,'b-','Linewidth',1);
    hold off
    
    %         subplot(4,1,3:4);
    %         p1 = plot(Date(~isnan(coarse_sm)),coarse_sm(~isnan(coarse_sm)),'b--','Linewidth',0.1);
    %         hold on
    %         p2 = plot(Date(~isnan(fine_sm)),fine_sm(~isnan(fine_sm)),'r-','Linewidth',0.5);
    %         hold off
    
    hleg2 = legend([p1,p2,p3],...
        ['Coarse SM (R= ',num2str(corr_coarse),')'],...%'Coarse SM',...
        ['Fine SM (R= ',num2str(corr_fine),')'],...%'Fine SM',...
        ['In situ SM (',stn_name,')'],...
        'Location','northeast',...
        'Orientation','horizontal');
    
    set(hleg2,'Interpreter','none')
    
%     hleg1 = legend([p1,p2],...
%         ['Coarse SM (R= ',num2str(corr_coarse),')'],...
%         ['Fine SM (R= ',num2str(corr_fine),')'],...
%         'Location','northoutside',...
%         'Orientation','vertical');
    
    xData = linspace(Date(1,1), Date(end,1),9);
    xData = double(xData);
    set(gca,'XTick',xData);
    set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));
    axis tight
    
    ylabel(['Soil Moisture (','m^3','/','m^3',')']);
    ylim([0 0.6])
    
    set(findall(gcf,'-property','FontSize'),'FontSize',15)
    
    saveas(gcf,['Results_figures/',stn_name],'fig');
    saveas(gcf,['Results_figures/',stn_name],'tif');
    
%     close all
    
end

% Overlaying all time series
a = 5;

allData_1 = Dataset_all{stnIdx_toPlot(1,1), 25};
Date = allData_1(:,1);
coarse_sm = allData_1(:,3);
fine_sm1 = allData_1(:,4);

allData_1 = Dataset_all{stnIdx_toPlot(2,1), 25};
fine_sm2 = allData_1(:,4);

allData_1 = Dataset_all{stnIdx_toPlot(3,1), 25};
fine_sm3 = allData_1(:,4);

c = ones(size(fine_sm1));

figure('units','normalized','outerposition',[0 0 1 1]);
subplot(4,1,3:4);

p1 = scatter(Date,coarse_sm,a,c,'filles','o',...
    'MarkerEdgeColor',[77/255, 77/255, 77/255],...
    'MarkerFaceColor',[77/255, 77/255, 77/255]); 
hold on
p21 = scatter(Date,fine_sm1,a,c,'filles','o',...
    'MarkerEdgeColor',[178/255, 24/255, 43/255],...
    'MarkerFaceColor',[178/255, 24/255, 43/255]); 
p22 = scatter(Date,fine_sm2,a,c,'filles','o',...
    'MarkerEdgeColor',[253/255, 219/255, 199/255],...
    'MarkerFaceColor',[253/255, 219/255, 199/255]); 
p23 = scatter(Date,fine_sm3,a,c,'filles','o',...
    'MarkerEdgeColor',[33/255, 102/255, 172/255],...
    'MarkerFaceColor',[33/255, 102/255, 172/255]); 

hold off



hleg2 = legend([p1,p21,p22,p23],...
    'Coarse SM',...
    'SCAN-AAMU-jtg',...
    'SCAN-BraggFarm',...
    'SCAN-WTARS',...
    'Location','northoutside',...
    'Orientation','horizontal');

xData = linspace(Date(1,1), Date(end,1),9);
xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));
axis tight

ylabel(['Soil Moisture (','m^3','/','m^3',')']);
ylim([0 1])

set(findall(gcf,'-property','FontSize'),'FontSize',15)

saveas(gcf,'Results_figures/allScatter','fig');
saveas(gcf,'Results_figures/allScatter','tif');

%% Time series of sample locations - VTCI

clear; close all; clc

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat')
load('TRMM.mat')
precip = p;

var_sorting = [];
for i =1:size(Dataset_all,1)
    
    no_data = Dataset_all{i, 8};
    temp_absR = Dataset_all{i, 9} - Dataset_all{i, 10};   
    var_sorting = [var_sorting;i,no_data,temp_absR];
    
end

no_data = var_sorting(:,2);
var_sorting((no_data<100),:) = [];

var_sorting = sortrows(var_sorting,-3);

stnIdx_high = var_sorting(1:3,1); % high variability
stnIdx_toPlot = stnIdx_high;

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(20130101 == date_list_selected(:,1));
endDate_pro_idx = find(20151231 == date_list_selected(:,1));

a = 10;
mean_insituSM = [];
for i = 1:size(stnIdx_toPlot,1)
    
    stn_name = Dataset_all{stnIdx_toPlot(i,1), 3};
    
    Row_stn = Dataset_all{stnIdx_toPlot(i,1), 1};
    Col_stn = Dataset_all{stnIdx_toPlot(i,1), 2};
    
    p_stn = precip(Row_stn,Col_stn,:); p_stn = p_stn(:);
    p_stn(1:startDate_pro_idx-1) = [];
    
    allData_1 = Dataset_all{stnIdx_toPlot(i,1), 25};
    Date = allData_1(:,1);
    
    insitu_sm_1 = allData_1(:,2);
    mean_insitu_1 = nanmean(insitu_sm_1);
    std_insitu_1 = nanstd(insitu_sm_1);
    
    mean_insituSM = [mean_insituSM; nanmean(insitu_sm_1)];
    
    coarse_sm = allData_1(:,3);
    mean_coarse = nanmean(coarse_sm);
    std_coarse = nanstd(coarse_sm);
    coarse_sm = (coarse_sm - mean_coarse).*std_insitu_1/std_coarse + mean_insitu_1;
    
    corr_coarse = round(Dataset_all{stnIdx_toPlot(i,1), 9},2);
%     idx=find(~isnan(coarse_sm));
%     coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
    
    fine_sm = allData_1(:,4);
    mean_fine = nanmean(fine_sm);
    std_fine = nanstd(fine_sm);
    fine_sm = (fine_sm - mean_fine).*std_insitu_1/std_fine + mean_insitu_1;
    
    corr_fine = round(Dataset_all{stnIdx_toPlot(i,1), 10},2);
%     idx=find(~isnan(fine_sm));
%     fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');
    
    c = ones(size(fine_sm));
    
    figure('units','normalized','outerposition',[0 0 1 1]);
    subplot(4,1,1);
    p = bar(Date,p_stn,2,'b');
    axis tight
    h1 = gca;
    set(h1,'YLim',[0 100],'YTick',0:50:100,...
        'XTick',[],'XTickLabel',[],'Ydir','reverse')
    ylabel(h1,'P (mm)');
    
    subplot(4,1,3:4);
    p1 = scatter(Date,coarse_sm,a,c,'filles','o',...
        'MarkerEdgeColor',[103/255, 169/255, 207/255],...
        'MarkerFaceColor',[103/255, 169/255, 207/255]);    % plot(Date,coarse_sm,'b+','Linewidth',0.1);
    hold on
    p2 = scatter(Date,fine_sm,a,c,'filles','d',...
        'MarkerEdgeColor',[239/255, 138/255, 98/255],...
        'MarkerFaceColor',[239/255, 138/255, 98/255]); %plot(Date,fine_sm,'r*','Linewidth',0.1);
    p3 = plot(Date,insitu_sm_1,'b-','Linewidth',1);
    hold off
    
    %         subplot(4,1,3:4);
    %         p1 = plot(Date(~isnan(coarse_sm)),coarse_sm(~isnan(coarse_sm)),'b--','Linewidth',0.1);
    %         hold on
    %         p2 = plot(Date(~isnan(fine_sm)),fine_sm(~isnan(fine_sm)),'r-','Linewidth',0.5);
    %         hold off
    
    hleg2 = legend([p1,p2,p3],...
        ['Coarse SM (R= ',num2str(corr_coarse),')'],...%'Coarse SM',...
        ['Fine SM (R= ',num2str(corr_fine),')'],...%'Fine SM',...
        ['In situ SM (',stn_name,')'],...
        'Location','northeast',...
        'Orientation','horizontal');
    
    set(hleg2,'Interpreter','none')
    
%     hleg1 = legend([p1,p2],...
%         ['Coarse SM (R= ',num2str(corr_coarse),')'],...
%         ['Fine SM (R= ',num2str(corr_fine),')'],...
%         'Location','northoutside',...
%         'Orientation','vertical');
    
    xData = linspace(Date(1,1), Date(end,1),9);
    xData = double(xData);
    set(gca,'XTick',xData);
    set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));
    axis tight
    
    ylabel(['Soil Moisture (','m^3','/','m^3',')']);
    ylim([0 0.6])
    
    set(findall(gcf,'-property','FontSize'),'FontSize',15)
    
    saveas(gcf,['Results_figures/',stn_name,'_VTCI'],'fig');
    saveas(gcf,['Results_figures/',stn_name,'_VTCI'],'tif');
    
    close all
    
end


%% 1:1 plots of sample locations

clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const20_1.mat')

stnIdx_low = 66:68; stnIdx_low = stnIdx_low';

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(20130101 == date_list_selected(:,1));
endDate_pro_idx = find(20151231 == date_list_selected(:,1));


for i = 1:size(stnIdx_low,1)
    
    stn_name = Dataset_all{stnIdx_low(i,1), 3};
    
    allData_1 = Dataset_all{stnIdx_low(i,1), 25};
    Date = allData_1(:,1);
    
    insitu_sm_1 = allData_1(:,2);
%     mean_insitu = nanmean(insitu_sm);
%     std_insitu = nanstd(insitu_sm);
%     insitu_sm = smoothn(insitu_sm,10^-6);
    
    coarse_sm = allData_1(:,3);
%     mean_coarse = nanmean(coarse_sm);
%     std_coarse = nanstd(coarse_sm);    
%     coarse_sm = (coarse_sm - mean_coarse).*std_insitu/std_coarse + mean_insitu;
%     coarse_sm = smoothn(coarse_sm,10^-6);
    corr_coarse = round(Dataset_all{stnIdx_low(i,1), 9},2);
%     idx=find(~isnan(coarse_sm));
%     coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
    
    fine_sm = allData_1(:,4);    
%     mean_fine = nanmean(fine_sm);
%     std_fine = nanstd(fine_sm);
%     fine_sm = (fine_sm - mean_fine).*std_insitu/std_fine + mean_insitu;
%     fine_sm = smoothn(fine_sm,10^-6);
    corr_fine = round(Dataset_all{stnIdx_low(i,1), 10},2);
%     idx=find(~isnan(fine_sm));
%     fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');

    x = coarse_sm;
    y = fine_sm;
    c = ones(size(fine_sm));
%     a = 10;

    figure('units','normalized','outerposition',[0 0 1 1]);
    h1 = plot([0 1],[0 1],'k-.','linewidth',1);
    hold on
    scatter(x,y,[],c,'filles','o')
    
    mdl = fitlm(x,y);
    Intercept = table2array(mdl.Coefficients(1,1));
    Slope = round(table2array(mdl.Coefficients(2,1)),2);
    y_hat = predict(mdl,x);
    [xx,ind] = sort(x);
    h2 = plot(xx,y_hat(ind),'r--','linewidth',1);
    hold off    
    
    map = cbrewer('seq', 'Blues', 1);
    colormap(map)
%     caxis([0 0.6])
%     cbar = colorbar('Ticks',0:0.1:0.6);
%     ylabel(cbar, 'In situ SM');
    
    
    set(gca,'xlim',[0 1],'ylim',[0 1]);
    set(gca,'Xtick',0:0.2:1.0);
    set(gca,'Ytick',0:0.2:1.0);    
    grid on
    
    axis square
    
    xlabel (['Coarse SM (','m^3','/','m^3',')']);
    ylabel (['Fine SM (','m^3','/','m^3',')']);    
    
    hleg = legend([h1,h2],...
        '1:1 line',...
        'Linear regression line',...
        'Location','northwest');
        
%         ['Linear regression (slope = ',num2str(Slope),')'],...
    
    set(findall(gcf,'-property','FontSize'),'FontSize',20)    
    
%     saveas(gcf,['Results_figures/',stn_name,'_scatter'],'fig');
    saveas(gcf,['Results_figures/',stn_name,'_scatter'],'tif');
    
end

% %% Box plots - coarse SM
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_MEM_const20_1.mat')
% myResults1_coarse = Dataset_all;
% load('Results_MED_LPRM_NDVI_MEM_const20_2.mat')
% myResults2_coarse = Dataset_all;
% load('Results_MED_LPRM_NDVI_MEM_const20_4.mat')
% myResults4_coarse = Dataset_all;
% load('Results_MED_LPRM_NDVI_MEM_const20_8.mat')
% myResults8_coarse = Dataset_all;
% 
% all_label_name = {'TS 1','TS 2','TS 4','TS 8'};
% 
% w_lth = 1.5;
% 
% % R
% R_1_coarse = cell2mat(myResults1_coarse(:,9)); 
% R_2_coarse = cell2mat(myResults2_coarse(:,9)); 
% R_4_coarse = cell2mat(myResults4_coarse(:,9)); 
% R_8_coarse = cell2mat(myResults8_coarse(:,9)); 
% 
% corr_data = [[R_1_coarse,1*ones(size(R_1_coarse))];[R_2_coarse,2*ones(size(R_2_coarse))];...
%     [R_4_coarse,3*ones(size(R_4_coarse))];[R_8_coarse,4*ones(size(R_8_coarse))]];    
% 
% % RMSE
% RMSE_1_coarse = cell2mat(myResults1_coarse(:,11)); 
% RMSE_2_coarse = cell2mat(myResults2_coarse(:,11)); 
% RMSE_4_coarse = cell2mat(myResults4_coarse(:,11)); 
% RMSE_8_coarse = cell2mat(myResults8_coarse(:,11)); 
% 
% rmse_data = [[RMSE_1_coarse,1*ones(size(RMSE_1_coarse))];[RMSE_2_coarse,2*ones(size(RMSE_2_coarse))];...
%     [RMSE_4_coarse,3*ones(size(RMSE_4_coarse))];[RMSE_8_coarse,4*ones(size(RMSE_8_coarse))]];    
% 
% % Bias
% Bias_1_coarse = cell2mat(myResults1_coarse(:,13)); 
% Bias_2_coarse = cell2mat(myResults2_coarse(:,13)); 
% Bias_3_coarse = cell2mat(myResults4_coarse(:,13)); 
% Bias_4_coarse = cell2mat(myResults8_coarse(:,13)); 
% 
% bias_data = [[Bias_1_coarse,1*ones(size(Bias_1_coarse))];[Bias_2_coarse,2*ones(size(Bias_2_coarse))];...
%     [Bias_3_coarse,3*ones(size(Bias_3_coarse))];[Bias_4_coarse,4*ones(size(Bias_4_coarse))]];    
% 
% % ubRMSE
% ubRMSE_1_coarse = cell2mat(myResults1_coarse(:,16)); 
% ubRMSE_2_coarse = cell2mat(myResults2_coarse(:,16)); 
% ubRMSE_4_coarse = cell2mat(myResults4_coarse(:,16)); 
% ubRMSE_8_coarse = cell2mat(myResults8_coarse(:,16)); 
% 
% ubrmse_data = [[ubRMSE_1_coarse,1*ones(size(ubRMSE_1_coarse))];[ubRMSE_2_coarse,2*ones(size(ubRMSE_2_coarse))];...
%     [ubRMSE_4_coarse,3*ones(size(ubRMSE_4_coarse))];[ubRMSE_8_coarse,4*ones(size(ubRMSE_8_coarse))]];    
% 
% 
% % Plotting results
% figure('units','normalized','outerposition',[0 0 1 1]);
% 
% % R
% subplot(1,4,1); 
% h = boxplot(corr_data(:,1),corr_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(R_coarse),nanmean(R_fine_my),nanmean(R_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 1]); % optimal Ns
% set(gca,'Ytick',0:0.2:1);
% 
% axis square
% grid on
% 
% ylabel('R')
% % title('R');
% 
% % RMSE
% subplot(1,4,2);
% h = boxplot(rmse_data(:,1),rmse_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(RMSE_coarse),nanmean(RMSE_fine_my),nanmean(RMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['RMSE (','m^3','/','m^3',')'])
% % title('RMSE');
% 
% % Bias
% subplot(1,4,3);
% h = boxplot(bias_data(:,1),bias_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(Bias_coarse),nanmean(Bias_fine_my),nanmean(Bias_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[-0.5, 0.2]); % optimal Ns
% set(gca,'Ytick',-0.5:0.1:0.2);
% 
% axis square
% grid on
% 
% ylabel(['Bias (','m^3','/','m^3',')'])
% % title('Bias');
% 
% % ubRMSE
% subplot(1,4,4);
% h = boxplot(ubrmse_data(:,1),ubrmse_data(:,2),'Labels',all_label_name,....
%    'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(ubRMSE_coarse),nanmean(ubRMSE_fine_my),nanmean(ubRMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.3]); % optimal Ns
% set(gca,'Ytick',0:0.05:0.3);
% 
% axis square
% grid on
% 
% ylabel(['ubRMSE (','m^3','/','m^3',')'])
% % title('ubRMSE');
% 
% saveas(gcf,['Results_figures/','all_matrics_NDVI_Coarse'],'tif');
% 
% 
% %% Box plots - time dependent
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_MEM_const20_1.mat')
% myResults1_TD = Dataset_all;
% load('Results_MED_LPRM_NDVI_MEM_const20_2.mat')
% myResults2_TD = Dataset_all;
% load('Results_MED_LPRM_NDVI_MEM_const20_4.mat')
% myResults4_TD = Dataset_all;
% load('Results_MED_LPRM_NDVI_MEM_const20_8.mat')
% myResults8_TD = Dataset_all;
% 
% all_label_name = {'TS 1','TS 2','TS 4','TS 8'};
% 
% w_lth = 1.5;
% 
% % R
% R_1_TD = cell2mat(myResults1_TD(:,10)); 
% R_2_TD = cell2mat(myResults2_TD(:,10)); 
% R_4_TD = cell2mat(myResults4_TD(:,10)); 
% R_8_TD = cell2mat(myResults8_TD(:,10)); 
% 
% corr_data = [[R_1_TD,1*ones(size(R_1_TD))];[R_2_TD,2*ones(size(R_2_TD))];...
%     [R_4_TD,3*ones(size(R_4_TD))];[R_8_TD,4*ones(size(R_8_TD))]];    
% 
% % RMSE
% RMSE_1_TD = cell2mat(myResults1_TD(:,12)); 
% RMSE_2_TD = cell2mat(myResults2_TD(:,12)); 
% RMSE_4_TD = cell2mat(myResults4_TD(:,12)); 
% RMSE_8_TD = cell2mat(myResults8_TD(:,12)); 
% 
% rmse_data = [[RMSE_1_TD,1*ones(size(RMSE_1_TD))];[RMSE_2_TD,2*ones(size(RMSE_2_TD))];...
%     [RMSE_4_TD,3*ones(size(RMSE_4_TD))];[RMSE_8_TD,4*ones(size(RMSE_8_TD))]];    
% 
% % Bias
% Bias_1_TD = cell2mat(myResults1_TD(:,14)); 
% Bias_2_TD = cell2mat(myResults2_TD(:,14)); 
% Bias_3_TD = cell2mat(myResults4_TD(:,14)); 
% Bias_4_TD = cell2mat(myResults8_TD(:,14)); 
% 
% bias_data = [[Bias_1_TD,1*ones(size(Bias_1_TD))];[Bias_2_TD,2*ones(size(Bias_2_TD))];...
%     [Bias_3_TD,3*ones(size(Bias_3_TD))];[Bias_4_TD,4*ones(size(Bias_4_TD))]];    
% 
% % ubRMSE
% ubRMSE_1_TD = cell2mat(myResults1_TD(:,16)); 
% ubRMSE_2_TD = cell2mat(myResults2_TD(:,16)); 
% ubRMSE_4_TD = cell2mat(myResults4_TD(:,16)); 
% ubRMSE_8_TD = cell2mat(myResults8_TD(:,16)); 
% 
% ubrmse_data = [[ubRMSE_1_TD,1*ones(size(ubRMSE_1_TD))];[ubRMSE_2_TD,2*ones(size(ubRMSE_2_TD))];...
%     [ubRMSE_4_TD,3*ones(size(ubRMSE_4_TD))];[ubRMSE_8_TD,4*ones(size(ubRMSE_8_TD))]];    
% 
% 
% % Plotting results
% figure('units','normalized','outerposition',[0 0 1 1]);
% 
% % R
% subplot(1,4,1); 
% h = boxplot(corr_data(:,1),corr_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(R_coarse),nanmean(R_fine_my),nanmean(R_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 1]); % optimal Ns
% set(gca,'Ytick',0:0.2:1);
% 
% axis square
% grid on
% 
% ylabel('R')
% % title('R');
% 
% % RMSE
% subplot(1,4,2);
% h = boxplot(rmse_data(:,1),rmse_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(RMSE_coarse),nanmean(RMSE_fine_my),nanmean(RMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['RMSE (','m^3','/','m^3',')'])
% % title('RMSE');
% 
% % Bias
% subplot(1,4,3);
% h = boxplot(bias_data(:,1),bias_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(Bias_coarse),nanmean(Bias_fine_my),nanmean(Bias_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[-0.5, 0.2]); % optimal Ns
% set(gca,'Ytick',-0.5:0.1:0.2);
% 
% axis square
% grid on
% 
% ylabel(['Bias (','m^3','/','m^3',')'])
% % title('Bias');
% 
% % ubRMSE
% subplot(1,4,4);
% h = boxplot(ubrmse_data(:,1),ubrmse_data(:,2),'Labels',all_label_name,....
%    'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(ubRMSE_coarse),nanmean(ubRMSE_fine_my),nanmean(ubRMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.3]); % optimal Ns
% set(gca,'Ytick',0:0.05:0.3);
% 
% axis square
% grid on
% 
% ylabel(['ubRMSE (','m^3','/','m^3',')'])
% % title('ubRMSE');
% 
% saveas(gcf,['Results_figures/','all_matrics_NDVI_TD'],'tif');
% 
% %% Box plots - time independent
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_PRO_1.mat')
% myResults1_TI = Dataset_all;
% load('Results_MED_LPRM_NDVI_PRO_2.mat')
% myResults2_TI = Dataset_all;
% load('Results_MED_LPRM_NDVI_PRO_4.mat')
% myResults4_TI = Dataset_all;
% load('Results_MED_LPRM_NDVI_PRO_8.mat')
% myResults8_TI = Dataset_all;
% 
% all_label_name = {'TS 1','TS 2','TS 4','TS 8'};
% 
% w_lth = 1.5;
% 
% % R
% R_1_TI = cell2mat(myResults1_TI(:,10)); 
% R_2_TI = cell2mat(myResults2_TI(:,10)); 
% R_4_TI = cell2mat(myResults4_TI(:,10)); 
% R_8_TI = cell2mat(myResults8_TI(:,10)); 
% 
% corr_data = [[R_1_TI,1*ones(size(R_1_TI))];[R_2_TI,2*ones(size(R_2_TI))];...
%     [R_4_TI,3*ones(size(R_4_TI))];[R_8_TI,4*ones(size(R_8_TI))]];    
% 
% % RMSE
% RMSE_1_TI = cell2mat(myResults1_TI(:,12)); 
% RMSE_2_TI = cell2mat(myResults2_TI(:,12)); 
% RMSE_4_TI = cell2mat(myResults4_TI(:,12)); 
% RMSE_8_TI = cell2mat(myResults8_TI(:,12)); 
% 
% rmse_data = [[RMSE_1_TI,1*ones(size(RMSE_1_TI))];[RMSE_2_TI,2*ones(size(RMSE_2_TI))];...
%     [RMSE_4_TI,3*ones(size(RMSE_4_TI))];[RMSE_8_TI,4*ones(size(RMSE_8_TI))]];    
% 
% % Bias
% Bias_1_TI = cell2mat(myResults1_TI(:,14)); 
% Bias_2_TI = cell2mat(myResults2_TI(:,14)); 
% Bias_3_TI = cell2mat(myResults4_TI(:,14)); 
% Bias_4_TI = cell2mat(myResults8_TI(:,14)); 
% 
% bias_data = [[Bias_1_TI,1*ones(size(Bias_1_TI))];[Bias_2_TI,2*ones(size(Bias_2_TI))];...
%     [Bias_3_TI,3*ones(size(Bias_3_TI))];[Bias_4_TI,4*ones(size(Bias_4_TI))]];    
% 
% % ubRMSE
% ubRMSE_1_TI = cell2mat(myResults1_TI(:,16)); 
% ubRMSE_2_TI = cell2mat(myResults2_TI(:,16)); 
% ubRMSE_4_TI = cell2mat(myResults4_TI(:,16)); 
% ubRMSE_8_TI = cell2mat(myResults8_TI(:,16)); 
% 
% ubrmse_data = [[ubRMSE_1_TI,1*ones(size(ubRMSE_1_TI))];[ubRMSE_2_TI,2*ones(size(ubRMSE_2_TI))];...
%     [ubRMSE_4_TI,3*ones(size(ubRMSE_4_TI))];[ubRMSE_8_TI,4*ones(size(ubRMSE_8_TI))]];    
% 
% 
% % Plotting results
% figure('units','normalized','outerposition',[0 0 1 1]);
% 
% % R
% subplot(1,4,1); 
% h = boxplot(corr_data(:,1),corr_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(R_coarse),nanmean(R_fine_my),nanmean(R_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 1]); % optimal Ns
% set(gca,'Ytick',0:0.2:1);
% 
% axis square
% grid on
% 
% ylabel('R')
% % title('R');
% 
% % RMSE
% subplot(1,4,2);
% h = boxplot(rmse_data(:,1),rmse_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(RMSE_coarse),nanmean(RMSE_fine_my),nanmean(RMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['RMSE (','m^3','/','m^3',')'])
% % title('RMSE');
% 
% % Bias
% subplot(1,4,3);
% h = boxplot(bias_data(:,1),bias_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(Bias_coarse),nanmean(Bias_fine_my),nanmean(Bias_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[-0.5, 0.2]); % optimal Ns
% set(gca,'Ytick',-0.5:0.1:0.2);
% 
% axis square
% grid on
% 
% ylabel(['Bias (','m^3','/','m^3',')'])
% % title('Bias');
% 
% % ubRMSE
% subplot(1,4,4);
% h = boxplot(ubrmse_data(:,1),ubrmse_data(:,2),'Labels',all_label_name,....
%    'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(ubRMSE_coarse),nanmean(ubRMSE_fine_my),nanmean(ubRMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.3]); % optimal Ns
% set(gca,'Ytick',0:0.05:0.3);
% 
% axis square
% grid on
% 
% ylabel(['ubRMSE (','m^3','/','m^3',')'])
% % title('ubRMSE');
% 
% saveas(gcf,['Results_figures/','all_matrics_NDVI_TI'],'tif');
% 
% 
% %% Box plots - time dependent vs. independent
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_MEM_const20_1.mat')
% myResults = Dataset_all;
% load('Results_MED_LPRM_NDVI_PRO_1.mat')
% urResults = Dataset_all;
% all_label_name = {'Coarse','TD','TI'};
% 
% w_lth = 1.5;
% 
% % R
% R_coarse = cell2mat(myResults(:,9)); % coarse SM
% R_fine_my = cell2mat(myResults(:,10)); % my SM
% R_fine_ur = cell2mat(urResults(:,10)); % your SM
% 
% corr_data = [[R_coarse,1*ones(size(R_coarse))];...
%     [R_fine_my,2*ones(size(R_fine_my))];[R_fine_ur,3*ones(size(R_fine_ur))]];    
% 
% % RMSE
% RMSE_coarse = cell2mat(myResults(:,11)); % coarse SM
% RMSE_fine_my = cell2mat(myResults(:,12)); % my SM
% RMSE_fine_ur = cell2mat(urResults(:,12)); % your SM
% 
% rmse_data = [[RMSE_coarse,1*ones(size(RMSE_coarse))];...
%     [RMSE_fine_my,2*ones(size(RMSE_fine_my))];[RMSE_fine_ur,3*ones(size(RMSE_fine_ur))]];
% 
% % Bias
% Bias_coarse = cell2mat(myResults(:,13)); % coarse SM
% Bias_fine_my = cell2mat(myResults(:,14)); % my SM
% Bias_fine_ur = cell2mat(urResults(:,14)); % your SM
% 
% bias_data = [[Bias_coarse,1*ones(size(Bias_coarse))];...
%     [Bias_fine_my,2*ones(size(Bias_fine_my))];[Bias_fine_ur,3*ones(size(Bias_fine_ur))]];    
% 
% % ubRMSE
% ubRMSE_coarse = cell2mat(myResults(:,15)); % coarse SM
% ubRMSE_fine_my = cell2mat(myResults(:,16)); % my SM
% ubRMSE_fine_ur = cell2mat(urResults(:,16)); % your SM
% 
% ubrmse_data = [[ubRMSE_coarse,1*ones(size(ubRMSE_coarse))];...
%     [ubRMSE_fine_my,2*ones(size(ubRMSE_fine_my))];[ubRMSE_fine_ur,3*ones(size(ubRMSE_fine_ur))]];    
% 
% % Plotting results
% figure('units','normalized','outerposition',[0 0 1 1]);
% 
% % R
% subplot(1,4,1); 
% h = boxplot(corr_data(:,1),corr_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(R_coarse),nanmean(R_fine_my),nanmean(R_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 1]); % optimal Ns
% set(gca,'Ytick',0:0.2:1);
% 
% axis square
% grid on
% 
% ylabel('R')
% % title('R');
% 
% % RMSE
% subplot(1,4,2);
% h = boxplot(rmse_data(:,1),rmse_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(RMSE_coarse),nanmean(RMSE_fine_my),nanmean(RMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['RMSE (','m^3','/','m^3',')'])
% % title('RMSE');
% 
% % Bias
% subplot(1,4,3);
% h = boxplot(bias_data(:,1),bias_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(Bias_coarse),nanmean(Bias_fine_my),nanmean(Bias_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[-0.5, 0.2]); % optimal Ns
% set(gca,'Ytick',-0.5:0.1:0.2);
% 
% axis square
% grid on
% 
% ylabel(['Bias (','m^3','/','m^3',')'])
% % title('Bias');
% 
% % ubRMSE
% subplot(1,4,4);
% h = boxplot(ubrmse_data(:,1),ubrmse_data(:,2),'Labels',all_label_name,....
%    'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(ubRMSE_coarse),nanmean(ubRMSE_fine_my),nanmean(ubRMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.3]); % optimal Ns
% set(gca,'Ytick',0:0.05:0.3);
% 
% axis square
% grid on
% 
% ylabel(['ubRMSE (','m^3','/','m^3',')'])
% % title('ubRMSE');
% 
% saveas(gcf,['Results_figures/','all_matrics_TD_vs_TI'],'tif');


% all_data = [];
% for i = 1:size(Dataset_all,1)
%     
%     ROW = Dataset_all{i, 1};
%     COL = Dataset_all{i, 2};
%     
%     tempR = R_all(ROW,COL,:);  tempR = tempR(:);
%     plot(tempR,'k.','MarkerSize',0.1);
%     
%     if i ==1
%         hold on
%     end
%     
%     all_data = [all_data,tempR];
%     
% end
% 
% averageR = nanmean(all_data,2);
% 
% p1 = plot(averageR,'b-','LineWidth',1);
% 
% 
% hold off
% set(gca,'xlim',[0 10],'ylim',[-1 1]);
% set(gca,'Xtick',0:10:150);
% set(gca,'Ytick',-1:0.2:1);
% grid on
% 
% xlabel ('Moving windows (days)');
% ylabel ('R_{SM-VI}');












% % clear; close all; clc
% 
% % load('E:\01.UNSW-PhD\06. Papers\2016\03. SM disaggregation\USA\Results_datasets\LP_LPRM_NDVI_VTCI_GRID_const30.mat')
% 
% for dateIdx = 1:1248
%     test = R_all(:,:,dateIdx);
%     imagesc(test);
%     colorbar
% end
% 
% 
% 
% 
% 
% maxR = max(R_all, [],3);
% maxR(tc >10 | wf >10) = NaN;
% figure; imagesc(maxR)
% 
% % minR = min(R_all, [],3);
% % minR(tc >10 | wf >10) = NaN;
% % figure; imagesc(minR)
% 
% K(tc >10 | wf >10) = NaN;
% figure; imagesc(K)
% 
% 
% Row = 17; Col = 18;
% test = R_all(Row, Col, :); test = test(:); 
% figure;plot(test); 
% hold on
% test = R_smooth(Row, Col, :); test = test(:); 
% plot(test); 
% 
% Row = 29; Col = 197;
% test = LPRM_od6(Row, Col, :); test = test(:); 
% plot(test); 
% 
% % tempLst = ERA_st(Row, Col, :); tempLst = tempLst(:);
% % figure; plot(tempLst);









% % Spatial R vs. Temporal R
% 
% clear; close all; clc
% 
% % To make the list of date from date to date
% from_year = 2010; to_year = 2020;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
% endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing
% 
% load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);
% 
% load('LPRM_raw.mat')
% load('NDVI_COA_smoothn_daily.mat')
% load('Results_MED_LPRM_NDVI_MEM_const20_1.mat')
% 
% %% temporal R
% 
% R_temporal = single(NaN*ones(101,233));
% for row = 1:101
%     tic
%     for col = 1:233
%         
%         if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
%                 tc(row, col) < 10 && wf(row, col) < 10
%             
%             smData = sm(row,col,startInd_pro:endInd_pro); smData = smData(:);            
%             viData = ndvi(row,col,startInd_pro:endInd_pro);viData=viData(:);
%                         
%             [R,~] = corrcoef(smData,viData,'rows','pairwise');
%             
%             R_temporal(row,col) = R(2,1);
%             
%         end
%     end
%     toc
% end
% 
% % Spatial map of tempR
% R_temporal(tc >10 | wf >10 | coastline_map~= 1) = NaN;
% globalMap = single(NaN*ones(720,1440));
% globalMap(163:263,221:453) = R_temporal;
% 
% lat = -89.875:0.25:90;
% lon = -179.875:0.25:180;
% [lon, lat]=meshgrid(lon,lat);
% lat=flipud(lat);
% latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
% coast=load('coast');
% load worldlo
% 
% figure('units','normalized','outerposition',[0 0 1 1]);    
%     
% axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
%     'MapLonLimit',lonlim,'MLineLocation',10,...
%     'PLineLocation',10,...    
%     'MLabelParallel','south','Grid','on')
% 
% hold on
% 
% h = displaym(POline);
% set(h,'color','k')
% 
% pcolorm(lat,lon,globalMap);
% framem('FEdgeColor','black','FLineWidth',1)
% mlabel('MLabelLocation',-180:20:180,'FontSize',8)
% plabel('PLabelLocation',-90:10:90,'FontSize',8)
% axis off
% axis tight
% 
% colorScheme = cbrewer('div', 'RdYlBu', 20);
% colormap(colorScheme)
% caxis([-1 1])
% cbar = colorbar('Ticks',[-0.8:0.4:0.8]);
% ylabel(cbar,'R_{SM-NDVI}')
% 
% 
% msize = 10; lw = 2;
% no_stations = length(Dataset_all);
% for i=1:no_stations
%     
%     plotm(Dataset_all{i,4}, Dataset_all{i,5},...
%         'r+','MarkerSize', msize,'LineWidth',lw);       
% 
% end
% 
% hold off
% 
% set(gca,'fontsize',15);
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% set(cbar,'fontsize',15);
% 
% saveas(gcf,'Results_figures/tempRwVTCI','fig');    
% saveas(gcf,'Results_figures/tempRwVTCI','tif');    
% 
% mean_temporalR = nanmean(R_temporal(:));
% std_temporalR = nanstd(R_temporal(:));
% quantile_temporalR = quantile(R_temporal(:),[0.25 0.50 0.75]);
% noData_temporalR = sum(~isnan(R_temporal(:)));
% noData_temporalR3 = sum(R_temporal(:)>0.6);
% percent3 = noData_temporalR3/noData_temporalR;
% SEM_temporalR = nanstd(R_temporal(:))/sqrt(noData_temporalR); % Standard Error
% ts_temporalR = tinv([0.025  0.975],noData_temporalR-1);      % T-Score
% CI_temporalR = mean_temporalR + ts_temporalR*SEM_temporalR;    % Confidence Intervals
% 
% % Histogram of tempR
% h_temporalR = histogram(R_temporal(:),100,...
%     'EdgeColor','k','FaceColor','k');
% hold on
% p1 = plot([mean_temporalR, mean_temporalR], [0, 347],'r-','Linewidth',2);
% % plot([quantile_temporalR(1,1), quantile_temporalR(1,1)], [0, 300],'b-')
% % plot([quantile_temporalR(1,2), quantile_temporalR(1,2)], [0, 300],'b-')
% % plot([quantile_temporalR(1,3), quantile_temporalR(1,3)], [0, 300],'b-')
% hold off
% 
% xlabel ('R_{SM-VTCI}');
% ylabel ('Number of grid cells');
% 
% set(gca,'fontsize',15);
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% hleg = legend(p1,['Mean of R (',num2str(round(mean_temporalR,2)),')']);    
% 
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Interpreter', 'none','Location','northeast',...
%     'fontSize',10);
% 
% saveas(gcf,'Results_figures/histogramTempR','fig');    
% saveas(gcf,'Results_figures/histogramTempR','tif');    
% 
% 
% %% Spatial R 
% 
% smData_all = sm(:,:,startInd_pro:endInd_pro);
% viData_all = ndvi(:,:,startInd_pro:endInd_pro);
% 
% R_spatial = [];
% for i = 1:size(smData_all,3)
%     
%     temp_smData = smData_all(:,:,i); temp_smData = temp_smData(:);
%     temp_viData = viData_all(:,:,i); temp_viData = temp_viData(:);
%     
%     [R,~] = corrcoef(temp_smData,temp_viData,'rows','pairwise');
%             
%     R_spatial = [R_spatial;R(2,1)];
%     
% end
% 
% mean_spatialRsqaured = nanmean(R_spatial(:));
% std_spatialRsqaured = nanstd(R_spatial(:));
% quantile_spatialRsqaured = quantile(R_spatial(:),[0.25 0.50 0.75]);
% noData_spatialRsqaured = sum(~isnan(R_spatial(:)));
% noData_spatialRsqaured3 = sum(R_spatial(:)>0.6);
% percent3 = noData_spatialRsqaured3/noData_spatialRsqaured;
% SEM_spatialRsqaured = nanstd(R_spatial(:))/sqrt(noData_spatialRsqaured); % Standard Error
% ts_spatialRsqaured = tinv([0.025  0.975],noData_spatialRsqaured-1);      % T-Score
% CI_spatialRsqaured = mean_spatialRsqaured + ts_spatialRsqaured*SEM_spatialRsqaured;    % Confidence Intervals
% 
% % Histogram of spatialR
% h_spatialRsqaured = histogram(R_spatial(:),100,...
%     'EdgeColor','k','FaceColor','k');
% hold on
% p1 = plot([mean_spatialRsqaured, mean_spatialRsqaured], [0, 29],'r-','Linewidth',2);
% % plot([quantile_spatialRsqaured(1,1), quantile_spatialRsqaured(1,1)], [0, 300],'b-')
% % plot([quantile_spatialRsqaured(1,2), quantile_spatialRsqaured(1,2)], [0, 300],'b-')
% % plot([quantile_spatialRsqaured(1,3), quantile_spatialRsqaured(1,3)], [0, 300],'b-')
% hold off
% 
% xlabel ('R_{SM-VTCI}');
% ylabel ('Number of days');
% 
% set(gca,'fontsize',15);
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% hleg = legend(p1,['Mean of R (',num2str(round(mean_spatialRsqaured,2)),')']);    
% 
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Interpreter', 'none','Location','northeast',...
%     'fontSize',10);
% 
% saveas(gcf,'Results_figures/histogramSpatialR','fig');    
% saveas(gcf,'Results_figures/histogramSpatialR','tif');    
% 
% %% Multiple histogram
% 
% % Histogram of spatialR
% h_spatialRsqaured = histogram(R_spatial(:),100,...
%     'EdgeColor','b','FaceColor','b','Normalization','probability');
% hold on
% 
% % Histogram of temporalR
% h_temporalR = histogram(R_temporal(:),100,...
%     'EdgeColor','r','FaceColor','r','Normalization','probability');
% p1 = plot(mean_spatialRsqaured,0.001,'k+','MarkerSize', 10,'Linewidth',1.5);
% p2 = plot(mean_temporalR,0.001,'kd','MarkerSize', 10,'Linewidth',1.5);
% hold off
% 
% xlabel ('Spatial / Temporal R_{SM-VTCI}');
% ylabel ('Probability');
% 
% set(gca,'fontsize',15);
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% hleg = legend([h_spatialRsqaured, h_temporalR,p1,p2],...
%     'Spatial R',...
%     'Temporal R',...
%     ['Mean of spatial R (',num2str(round(mean_spatialRsqaured,2)),')'],...
%     ['Mean of temporal R (',num2str(round(mean_temporalR,2)),')']);
% 
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Interpreter', 'none','Location','northwest',...
%     'fontSize',10);
% 
% saveas(gcf,'Results_figures/histogramBothR','fig');    
% saveas(gcf,'Results_figures/histogramBothR','tif');    


%% Location map

load('global_1km_dem.mat')
DEM = imresize(A_1km,1/25);
DEM = DEM(163:263,221:453);

load('coastline_map.mat'); 

globalMap = imresize(A_1km,1/25);
globalMap = single(globalMap);
globalMap(coastline_map == 0) = NaN;

lat=-89.875:0.25:90;
lon=-179.875:0.25:180;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',-180:10:180,...
    'PLineLocation',-90:10:90,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',-180:20:180,'FontSize',8)
plabel('PLabelLocation',-90:10:90,'FontSize',8)
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 60);
colorScheme = flipud(colorScheme);
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 3000])
cbar = colorbar('Ticks',0:500:3000,'location','southoutside');
ylabel(cbar,'Elevation (m)')

msize = 8; lw = 1.5;
for i = 1:size(Dataset_all,1)
    
    plotm(double(Dataset_all{i,4}), double(Dataset_all{i,5}),...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/StationLocation','fig');    
saveas(gcf,'Results_figures/StationLocation','tif');    
% 
% 
% 
% %% Sample location map
% 
% load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const60_1.mat')
% 
% stnIdx = 66:68; stnIdx = stnIdx';
% 
% load('global_1km_dem.mat')
% DEM = imresize(A_1km,1/25);
% DEM = DEM(163:263,221:453);
% 
% load('coastline_map.mat'); 
% 
% globalMap = imresize(A_1km,1/25);
% globalMap = single(globalMap);
% globalMap(coastline_map == 0) = NaN;
% 
% lat=-89.875:0.25:90;
% lon=-179.875:0.25:180;
% [lon, lat]=meshgrid(lon,lat);
% lat=flipud(lat);
% latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
% coast=load('coast');
% load worldlo
% 
% figure;%('units','normalized','outerposition',[0 0 1 1]);    
%     
% axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
%     'MapLonLimit',lonlim,'MLineLocation',-180:10:180,...
%     'PLineLocation',-90:10:90,...    
%     'MLabelParallel','north',...    
%     'Grid','on')
% 
% hold on
% 
% h = displaym(POline);
% set(h,'color','k')
% 
% pcolorm(lat,lon,globalMap);
% framem('FEdgeColor','black','FLineWidth',1)
% mlabel('MLabelLocation',-180:20:180,'FontSize',8)
% plabel('PLabelLocation',-90:10:90,'FontSize',8)
% axis off
% axis tight
% 
% colorScheme = cbrewer('div', 'RdYlBu', 60);
% colorScheme = flipud(colorScheme);
% % colorScheme = flipud(parula(30));
% colormap(colorScheme)
% caxis([0 3000])
% cbar = colorbar('Ticks',0:500:3000,'location','southoutside');
% ylabel(cbar,'Elevation (m)')
% 
% msize = 8; lw = 1.5;
% for i = 1:size(stnIdx,1)
%     
%     plotm(double(Dataset_all{stnIdx(i,1), 4}),  double(Dataset_all{stnIdx(i,1), 5}),...
%         'r+','MarkerSize', msize,'LineWidth',lw);       
% 
% end
% 
% hold off
% 
% set(gca,'fontsize',15);
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% set(cbar,'fontsize',15);
% 
% % saveas(gcf,'Results_figures/SmapleLocation','fig');    
% saveas(gcf,'Results_figures/SmapleLocation','tif');    
% 
% %% Sample mean SM map
% 
% clear; close all; clc
% 
% cellSizeFine = 0.01; % in degree
% cellSizeRatio =0.25/cellSizeFine;
% noCells = round(cellSizeRatio);
% 
% load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const60_1.mat')
% 
% stnIdx = 66:68; stnIdx = stnIdx';
% 
% meanFineSM = nanmean(Dataset_all{stnIdx(1,1), 28},3);
% lat_stn = Dataset_all{stnIdx(1,1), 4}; lat_stn = double(lat_stn);
% row_stn = ceil(((49.5-lat_stn)/cellSizeFine));
% r_start = ceil(cellSizeRatio*floor(row_stn/cellSizeRatio));
% 
% lon_stn = Dataset_all{stnIdx(1,1), 5}; lon_stn = double(lon_stn);
% col_stn = ceil(((125+lon_stn)/cellSizeFine));
% c_start = ceil(cellSizeRatio*floor(col_stn/cellSizeRatio));
% 
% globalMap = single(NaN*ones(2525,5825));
% globalMap(r_start:r_start+noCells-1,c_start:c_start+noCells-1) = meanFineSM;
% 
% lat = 24.25:0.01:49.50;
% lon = -125:0.01:-66.75;
% [lon, lat]=meshgrid(lon,lat);
% lat=flipud(lat);
% latlim=[round(lat_stn)-1 round(lat_stn)+1]; lonlim=[round(lon_stn)-1 round(lon_stn)+1]; % you can change this latlim and lonlim to define the window you want to show
% coast=load('coast');
% load worldlo
% 
% figure('units','normalized','outerposition',[0 0 1 1]);    
%     
% axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
%     'MapLonLimit',lonlim,'MLineLocation',10,...
%     'PLineLocation',10,...    
%     'MLabelParallel','south','Grid','on')
% 
% hold on
% 
% h = displaym(POline);
% set(h,'color','k')
% 
% pcolorm(lat,lon,globalMap);
% framem('FEdgeColor','black','FLineWidth',1)
% mlabel('MLabelLocation',round(lon_stn)-1:1:round(lon_stn)+1,'FontSize',8)
% plabel('PLabelLocation',round(lat_stn)-1:1:round(lat_stn)+1,'FontSize',8)
% axis off
% axis tight
% axis square
% 
% colorScheme = flipud(parula(20));
% colormap(colorScheme)
% caxis([0.214 0.226])
% cbar = colorbar;%('Ticks',0.44:0.005:0.465);
% ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])
% 
% 
% msize = 10; lw = 2;
% for i = 1:size(stnIdx,1)
%     
%     plotm(double(Dataset_all{stnIdx(i,1), 4}),  double(Dataset_all{stnIdx(i,1), 5}),...
%         'r+','MarkerSize', msize,'LineWidth',lw);       
% 
% end
% 
% hold off
% 
% set(gca,'fontsize',20);
% set(findall(gcf,'-property','FontSize'),'FontSize',20)
% set(cbar,'fontsize',15);
% 
% % saveas(gcf,'Results_figures/SampleAvgSM','fig');    
% saveas(gcf,'Results_figures/SampleAvgSM','tif');    
% 
% %% Time series of sample locations
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const60_1.mat')
% load('TRMM.mat')
% 
% stnIdx = 66:68; stnIdx = stnIdx';
% 
% Row_stn = Dataset_all{stnIdx(1,1), 1};
% Col_stn = Dataset_all{stnIdx(1,1), 2};
% 
% p_stn = p(Row_stn,Col_stn,:); p_stn = p_stn(:);
% 
% date_list = FUN_GenDateList(2010, 2020);
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% % Start and end date of satellite data and generate datenumber
% startDate_pro_idx = find(20130101 == date_list_selected(:,1));
% endDate_pro_idx = find(20151231 == date_list_selected(:,1));
% 
% p_stn(1:startDate_pro_idx-1) = [];
% a = 10;
% mean_insituSM = [];
% for i = 1:size(stnIdx,1)
%     
%     stn_name = Dataset_all{stnIdx(i,1), 3};
%     
%     allData = Dataset_all{stnIdx(i,1), 25};
%     Date = allData(:,1);
%     
%     insitu_sm = allData(:,2);
%     %     mean_insitu = nanmean(insitu_sm);
%     %     std_insitu = nanstd(insitu_sm);
%     
%     mean_insituSM = [mean_insituSM; nanmean(insitu_sm)];
%     
%     coarse_sm = allData(:,3);
%     %     mean_coarse = nanmean(coarse_sm);
%     %     std_coarse = nanstd(coarse_sm);
%     %     coarse_sm = (coarse_sm - mean_coarse).*std_insitu/std_coarse + mean_insitu;
%     
%     corr_coarse = round(Dataset_all{stnIdx(i,1), 9},2);
%     %     idx=find(~isnan(coarse_sm));
%     %     coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
%     
%     fine_sm = allData(:,4);
%     %     mean_fine = nanmean(fine_sm);
%     %     std_fine = nanstd(fine_sm);
%     %     fine_sm = (fine_sm - mean_fine).*std_insitu/std_fine + mean_insitu;
%     
%     corr_fine = round(Dataset_all{stnIdx(i,1), 10},2);
%     %     idx=find(~isnan(fine_sm));
%     %     fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');
%     
%     c = ones(size(fine_sm));
%     
%     figure('units','normalized','outerposition',[0 0 1 1]);
%     subplot(4,1,1);
%     p = bar(Date,p_stn,2,'b');
%     axis tight
%     h1 = gca;
%     set(h1,'YLim',[0 100],'YTick',0:50:100,...
%         'XTick',[],'XTickLabel',[],'Ydir','reverse')
%     ylabel(h1,'P (mm)');
%     
%     subplot(4,1,3:4);
%     p1 = scatter(Date,coarse_sm,a,c,'filles','o',...
%         'MarkerEdgeColor',[103/255, 169/255, 207/255],...
%         'MarkerFaceColor',[103/255, 169/255, 207/255]);    % plot(Date,coarse_sm,'b+','Linewidth',0.1);
%     hold on
%     p2 = scatter(Date,fine_sm,a,c,'filles','d',...
%         'MarkerEdgeColor',[239/255, 138/255, 98/255],...
%         'MarkerFaceColor',[239/255, 138/255, 98/255]); %plot(Date,fine_sm,'r*','Linewidth',0.1);
%     p3 = plot(Date,insitu_sm,'b-','Linewidth',1);
%     hold off
%     
%     %     subplot(4,1,3:4);
%     %     p1 = plot(Date(~isnan(coarse_sm)),coarse_sm(~isnan(coarse_sm)),'b--','Linewidth',0.1);
%     %     hold on
%     %     p2 = plot(Date(~isnan(fine_sm)),fine_sm(~isnan(fine_sm)),'r-','Linewidth',0.5);
%     %     hold off
%     
%     hleg2 = legend([p1,p2,p3],...
%         'Coarse SM',...
%         'Fine SM',...
%         ['In situ SM (',stn_name,')'],...
%         'Location','northeast',...
%         'Orientation','horizontal');
%     
%     set(hleg2,'Interpreter','none')
%     
%     %     hleg1 = legend([p1,p2],...
%     %         ['Coarse SM (R= ',num2str(corr_coarse),')'],...
%     %         ['Fine SM (R= ',num2str(corr_fine),')'],...
%     %         'Location','northoutside',...
%     %         'Orientation','vertical');
%     
%     xData = linspace(Date(1,1), Date(end,1),9);
%     xData = double(xData);
%     set(gca,'XTick',xData);
%     set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));
% %     axis tight
%     
%     ylabel(['Soil Moisture (','m^3','/','m^3',')']);
%     ylim([0 1])
%     
%     set(findall(gcf,'-property','FontSize'),'FontSize',15)
%     
%     saveas(gcf,['Results_figures/',stn_name],'fig');
%     saveas(gcf,['Results_figures/',stn_name],'tif');
%     
% end
% 
% % Overlaying all time series
% 
% a = 5;
% 
% allData = Dataset_all{stnIdx(1,1), 25};
% Date = allData(:,1);
% coarse_sm = allData(:,3);
% fine_sm1 = allData(:,4);
% 
% allData = Dataset_all{stnIdx(2,1), 25};
% fine_sm2 = allData(:,4);
% 
% allData = Dataset_all{stnIdx(3,1), 25};
% fine_sm3 = allData(:,4);
% 
% c = ones(size(fine_sm1));
% 
% figure('units','normalized','outerposition',[0 0 1 1]);
% subplot(4,1,3:4);
% 
% p1 = scatter(Date,coarse_sm,a,c,'filles','o',...
%     'MarkerEdgeColor',[77/255, 77/255, 77/255],...
%     'MarkerFaceColor',[77/255, 77/255, 77/255]); 
% hold on
% p21 = scatter(Date,fine_sm1,a,c,'filles','o',...
%     'MarkerEdgeColor',[178/255, 24/255, 43/255],...
%     'MarkerFaceColor',[178/255, 24/255, 43/255]); 
% p22 = scatter(Date,fine_sm2,a,c,'filles','o',...
%     'MarkerEdgeColor',[253/255, 219/255, 199/255],...
%     'MarkerFaceColor',[253/255, 219/255, 199/255]); 
% p23 = scatter(Date,fine_sm3,a,c,'filles','o',...
%     'MarkerEdgeColor',[33/255, 102/255, 172/255],...
%     'MarkerFaceColor',[33/255, 102/255, 172/255]); 
% 
% hold off
% 
% 
% 
% hleg2 = legend([p1,p21,p22,p23],...
%     'Coarse SM',...
%     'SCAN-AAMU-jtg',...
%     'SCAN-BraggFarm',...
%     'SCAN-WTARS',...
%     'Location','northoutside',...
%     'Orientation','horizontal');
% 
% xData = linspace(Date(1,1), Date(end,1),9);
% xData = double(xData);
% set(gca,'XTick',xData);
% set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));
% axis tight
% 
% ylabel(['Soil Moisture (','m^3','/','m^3',')']);
% ylim([0 1])
% 
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% saveas(gcf,'Results_figures/allScatter','fig');
% saveas(gcf,'Results_figures/allScatter','tif');
% 
% 
% %% 1:1 plots of sample locations
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const60_1.mat')
% 
% stnIdx = 66:68; stnIdx = stnIdx';
% 
% date_list = FUN_GenDateList(2010, 2020);
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% % Start and end date of satellite data and generate datenumber
% startDate_pro_idx = find(20130101 == date_list_selected(:,1));
% endDate_pro_idx = find(20151231 == date_list_selected(:,1));
% 
% 
% for i = 1:size(stnIdx,1)
%     
%     stn_name = Dataset_all{stnIdx(i,1), 3};
%     
%     allData = Dataset_all{stnIdx(i,1), 25};
%     Date = allData(:,1);
%     
%     insitu_sm = allData(:,2);
% %     mean_insitu = nanmean(insitu_sm);
% %     std_insitu = nanstd(insitu_sm);
% %     insitu_sm = smoothn(insitu_sm,10^-6);
%     
%     coarse_sm = allData(:,3);
% %     mean_coarse = nanmean(coarse_sm);
% %     std_coarse = nanstd(coarse_sm);    
% %     coarse_sm = (coarse_sm - mean_coarse).*std_insitu/std_coarse + mean_insitu;
% %     coarse_sm = smoothn(coarse_sm,10^-6);
%     corr_coarse = round(Dataset_all{stnIdx(i,1), 9},2);
% %     idx=find(~isnan(coarse_sm));
% %     coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
%     
%     fine_sm = allData(:,4);    
% %     mean_fine = nanmean(fine_sm);
% %     std_fine = nanstd(fine_sm);
% %     fine_sm = (fine_sm - mean_fine).*std_insitu/std_fine + mean_insitu;
% %     fine_sm = smoothn(fine_sm,10^-6);
%     corr_fine = round(Dataset_all{stnIdx(i,1), 10},2);
% %     idx=find(~isnan(fine_sm));
% %     fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');
% 
%     x = coarse_sm;
%     y = fine_sm;
%     c = ones(size(fine_sm));
% %     a = 10;
% 
%     figure('units','normalized','outerposition',[0 0 1 1]);
%     h1 = plot([0 1],[0 1],'k-.','linewidth',1);
%     hold on
%     scatter(x,y,[],c,'filles','o')
%     
%     mdl = fitlm(x,y);
%     Intercept = table2array(mdl.Coefficients(1,1));
%     Slope = round(table2array(mdl.Coefficients(2,1)),2);
%     y_hat = predict(mdl,x);
%     [xx,ind] = sort(x);
%     h2 = plot(xx,y_hat(ind),'r--','linewidth',1);
%     hold off    
%     
%     map = cbrewer('seq', 'Blues', 1);
%     colormap(map)
% %     caxis([0 0.6])
% %     cbar = colorbar('Ticks',0:0.1:0.6);
% %     ylabel(cbar, 'In situ SM');
%     
%     
%     set(gca,'xlim',[0 1],'ylim',[0 1]);
%     set(gca,'Xtick',0:0.2:1.0);
%     set(gca,'Ytick',0:0.2:1.0);    
%     grid on
%     
%     axis square
%     
%     xlabel (['Coarse SM (','m^3','/','m^3',')']);
%     ylabel (['Fine SM (','m^3','/','m^3',')']);    
%     
%     hleg = legend([h1,h2],...
%         '1:1 line',...
%         'Linear regression line',...
%         'Location','northwest');
%         
% %         ['Linear regression (slope = ',num2str(Slope),')'],...
%     
%     set(findall(gcf,'-property','FontSize'),'FontSize',20)    
%     
% %     saveas(gcf,['Results_figures/',stn_name,'_scatter'],'fig');
%     saveas(gcf,['Results_figures/',stn_name,'_scatter'],'tif');
%     
% end
% 
% %% Box plots from VTCI
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const60_1.mat')
% myResults = Dataset_all;
% load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat')
% urResults = Dataset_all;
% all_label_name = {'Coarse SM','Fine SM (Dep)','Fine SM (Ind)'};
% 
% w_lth = 1.5;
% 
% % R
% R_coarse = cell2mat(myResults(:,9)); % coarse SM
% R_fine_my = cell2mat(myResults(:,10)); % my SM
% R_fine_ur = cell2mat(urResults(:,10)); % your SM
% 
% corr_data = [[R_coarse,1*ones(size(R_coarse))];...
%     [R_fine_my,2*ones(size(R_fine_my))];[R_fine_ur,3*ones(size(R_fine_ur))]];    
% 
% % RMSE
% RMSE_coarse = cell2mat(myResults(:,11)); % coarse SM
% RMSE_fine_my = cell2mat(myResults(:,12)); % my SM
% RMSE_fine_ur = cell2mat(urResults(:,12)); % your SM
% 
% rmse_data = [[RMSE_coarse,1*ones(size(RMSE_coarse))];...
%     [RMSE_fine_my,2*ones(size(RMSE_fine_my))];[RMSE_fine_ur,3*ones(size(RMSE_fine_ur))]];
% 
% % Bias
% Bias_coarse = cell2mat(myResults(:,11)); % coarse SM
% Bias_fine_my = cell2mat(myResults(:,12)); % my SM
% Bias_fine_ur = cell2mat(urResults(:,12)); % your SM
% 
% bias_data = [[Bias_coarse,1*ones(size(Bias_coarse))];...
%     [Bias_fine_my,2*ones(size(Bias_fine_my))];[Bias_fine_ur,3*ones(size(Bias_fine_ur))]];    
% 
% % ubRMSE
% ubRMSE_coarse = cell2mat(myResults(:,11)); % coarse SM
% ubRMSE_fine_my = cell2mat(myResults(:,12)); % my SM
% ubRMSE_fine_ur = cell2mat(urResults(:,12)); % your SM
% 
% ubrmse_data = [[ubRMSE_coarse,1*ones(size(ubRMSE_coarse))];...
%     [ubRMSE_fine_my,2*ones(size(ubRMSE_fine_my))];[ubRMSE_fine_ur,3*ones(size(ubRMSE_fine_ur))]];    
% 
% % Plotting results
% figure('units','normalized','outerposition',[0 0 1 1]);
% 
% % R
% subplot(1,4,1); 
% h = boxplot(corr_data(:,1),corr_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(R_coarse),nanmean(R_fine_my),nanmean(R_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 1]); % optimal Ns
% set(gca,'Ytick',0:0.2:1);
% 
% axis square
% grid on
% 
% ylabel('R')
% % title('R');
% 
% % RMSE
% subplot(1,4,2);
% h = boxplot(rmse_data(:,1),rmse_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(RMSE_coarse),nanmean(RMSE_fine_my),nanmean(RMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['RMSE (','m^3','/','m^3',')'])
% % title('RMSE');
% 
% % Bias
% subplot(1,4,3);
% h = boxplot(bias_data(:,1),bias_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(Bias_coarse),nanmean(Bias_fine_my),nanmean(Bias_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['Bias (','m^3','/','m^3',')'])
% % title('Bias');
% 
% % ubRMSE
% subplot(1,4,4);
% h = boxplot(ubrmse_data(:,1),ubrmse_data(:,2),'Labels',all_label_name,....
%    'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(ubRMSE_coarse),nanmean(ubRMSE_fine_my),nanmean(ubRMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['ubRMSE (','m^3','/','m^3',')'])
% % title('ubRMSE');
% 
% saveas(gcf,['Results_figures/','all_matrics_VTCI'],'tif');
% 
% %% Box plots from NDVI
% 
% clear; close all; clc
% 
% load('Results_MED_LPRM_NDVI_MEM_const60_1.mat')
% myResults = Dataset_all;
% load('Results_MED_LPRM_NDVI_PRO_1.mat')
% urResults = Dataset_all;
% all_label_name = {'Coarse','Dep','Ind'};
% 
% w_lth = 1.5;
% 
% % R
% R_coarse = cell2mat(myResults(:,9)); % coarse SM
% R_fine_my = cell2mat(myResults(:,10)); % my SM
% R_fine_ur = cell2mat(urResults(:,10)); % your SM
% 
% corr_data = [[R_coarse,1*ones(size(R_coarse))];...
%     [R_fine_my,2*ones(size(R_fine_my))];[R_fine_ur,3*ones(size(R_fine_ur))]];    
% 
% % RMSE
% RMSE_coarse = cell2mat(myResults(:,11)); % coarse SM
% RMSE_fine_my = cell2mat(myResults(:,12)); % my SM
% RMSE_fine_ur = cell2mat(urResults(:,12)); % your SM
% 
% rmse_data = [[RMSE_coarse,1*ones(size(RMSE_coarse))];...
%     [RMSE_fine_my,2*ones(size(RMSE_fine_my))];[RMSE_fine_ur,3*ones(size(RMSE_fine_ur))]];
% 
% % Bias
% Bias_coarse = cell2mat(myResults(:,11)); % coarse SM
% Bias_fine_my = cell2mat(myResults(:,12)); % my SM
% Bias_fine_ur = cell2mat(urResults(:,12)); % your SM
% 
% bias_data = [[Bias_coarse,1*ones(size(Bias_coarse))];...
%     [Bias_fine_my,2*ones(size(Bias_fine_my))];[Bias_fine_ur,3*ones(size(Bias_fine_ur))]];    
% 
% % ubRMSE
% ubRMSE_coarse = cell2mat(myResults(:,11)); % coarse SM
% ubRMSE_fine_my = cell2mat(myResults(:,12)); % my SM
% ubRMSE_fine_ur = cell2mat(urResults(:,12)); % your SM
% 
% ubrmse_data = [[ubRMSE_coarse,1*ones(size(ubRMSE_coarse))];...
%     [ubRMSE_fine_my,2*ones(size(ubRMSE_fine_my))];[ubRMSE_fine_ur,3*ones(size(ubRMSE_fine_ur))]];    
% 
% % Plotting results
% figure('units','normalized','outerposition',[0 0 1 1]);
% 
% % R
% subplot(1,4,1); 
% h = boxplot(corr_data(:,1),corr_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(R_coarse),nanmean(R_fine_my),nanmean(R_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 1]); % optimal Ns
% set(gca,'Ytick',0:0.2:1);
% 
% axis square
% grid on
% 
% ylabel('R')
% % title('R');
% 
% % RMSE
% subplot(1,4,2);
% h = boxplot(rmse_data(:,1),rmse_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(RMSE_coarse),nanmean(RMSE_fine_my),nanmean(RMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['RMSE (','m^3','/','m^3',')'])
% % title('RMSE');
% 
% % Bias
% subplot(1,4,3);
% h = boxplot(bias_data(:,1),bias_data(:,2),'Labels',all_label_name,....
%     'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(Bias_coarse),nanmean(Bias_fine_my),nanmean(Bias_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['Bias (','m^3','/','m^3',')'])
% % title('Bias');
% 
% % ubRMSE
% subplot(1,4,4);
% h = boxplot(ubrmse_data(:,1),ubrmse_data(:,2),'Labels',all_label_name,....
%    'MedianStyle','target',...
%     'PlotStyle','compact','whisker',w_lth);
% % set(h,'linewidth',1);
% 
% % hold on
% % plot([nanmean(ubRMSE_coarse),nanmean(ubRMSE_fine_my),nanmean(ubRMSE_fine_ur)],'kd','linewidth',1);
% % hold off
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% 
% axis square
% grid on
% 
% ylabel(['ubRMSE (','m^3','/','m^3',')'])
% % title('ubRMSE');
% 
% saveas(gcf,['Results_figures/','all_matrics_NDVI'],'tif');
% 
% 
% % all_data = [];
% % for i = 1:size(Dataset_all,1)
% %     
% %     ROW = Dataset_all{i, 1};
% %     COL = Dataset_all{i, 2};
% %     
% %     tempR = R_all(ROW,COL,:);  tempR = tempR(:);
% %     plot(tempR,'k.','MarkerSize',0.1);
% %     
% %     if i ==1
% %         hold on
% %     end
% %     
% %     all_data = [all_data,tempR];
% %     
% % end
% % 
% % averageR = nanmean(all_data,2);
% % 
% % p1 = plot(averageR,'b-','LineWidth',1);
% % 
% % 
% % hold off
% % set(gca,'xlim',[0 10],'ylim',[-1 1]);
% % set(gca,'Xtick',0:10:150);
% % set(gca,'Ytick',-1:0.2:1);
% % grid on
% % 
% % xlabel ('Moving windows (days)');
% % ylabel ('R_{SM-VI}');
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% % % clear; close all; clc
% % 
% % % load('E:\01.UNSW-PhD\06. Papers\2016\03. SM disaggregation\USA\Results_datasets\LP_LPRM_NDVI_VTCI_GRID_const30.mat')
% % 
% % for dateIdx = 1:1248
% %     test = R_all(:,:,dateIdx);
% %     imagesc(test);
% %     colorbar
% % end
% % 
% % 
% % 
% % 
% % 
% % maxR = max(R_all, [],3);
% % maxR(tc >10 | wf >10) = NaN;
% % figure; imagesc(maxR)
% % 
% % % minR = min(R_all, [],3);
% % % minR(tc >10 | wf >10) = NaN;
% % % figure; imagesc(minR)
% % 
% % K(tc >10 | wf >10) = NaN;
% % figure; imagesc(K)
% % 
% % 
% % Row = 17; Col = 18;
% % test = R_all(Row, Col, :); test = test(:); 
% % figure;plot(test); 
% % hold on
% % test = R_smooth(Row, Col, :); test = test(:); 
% % plot(test); 
% % 
% % Row = 29; Col = 197;
% % test = LPRM_od6(Row, Col, :); test = test(:); 
% % plot(test); 
% % 
% % % tempLst = ERA_st(Row, Col, :); tempLst = tempLst(:);
% % % figure; plot(tempLst);