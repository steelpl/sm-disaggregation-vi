%% Location map

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])
load('global_1km_dem.mat')
DEM = imresize(A_1km,1/25);

a = 35.25; b = 44.25;
c = -10.25; d = 0.00;

ROW_start = (90-b)/0.25+1;
ROW_end = (90-a)/0.25;

COL_start = (180+c)/0.25+1;
COL_end = (180+d)/0.25;

DEM = DEM(ROW_start:ROW_end,COL_start:COL_end);

load('coastline_map.mat'); 

globalMap = imresize(A_1km,1/25);
globalMap = single(globalMap);
globalMap(coastline_map == 0) = NaN;

lat = -90:0.25:90-0.25;
lon = -180:0.25:180-0.25;

[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[a b]; lonlim=[c d]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',floor(c):2:ceil(d),...
    'PLineLocation',floor(a):2:ceil(b),...    
    'MLabelParallel','north',...    
    'Grid','off')


hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',floor(c):2:ceil(d),'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',floor(a):2:ceil(b),'FontSize',8,'PLabelRound',-2)
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 60);
colorScheme = flipud(colorScheme);
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 2000])
cbar = colorbar('Ticks',0:500:2000,'location','southoutside');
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
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/StationLocation_',RES],'tif');    

%% Sample location map with NDVI

load('NDVI_COA_daily.mat')
ndvi_mean = nanmean(vi_daily,3);
ndvi_std = nanstd(vi_daily,[],3);

ndvi = ndvi_mean;
% ndvi = ndvi_std./ndvi_mean;
load('coastline_map.mat'); 

globalMap = single(NaN(720,1440));

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

row_start = (90-b)/0.25;
row_end = (90-a)/0.25-1;

col_start = (180+c)/0.25+1;
col_end = (180+d)/0.25;

globalMap(row_start:row_end,col_start:col_end) = ndvi;

lat = -90:0.25:90-0.25;
lon = -180:0.25:180-0.25;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[a-0.125 b+0.125]; 
lonlim=[c-0.125 d+0.125]; 
coast=load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:0.25:d,...
    'PLineLocation',a:0.25:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight

% colorScheme = flipud(parula(30));
colorScheme = cbrewer('seq', 'YlGn', 30);
colormap(colorScheme)
% caxis([0 0.3])
% cbar = colorbar('Ticks',0:0.1:0.3,'location','southoutside');
% ylabel(cbar,'Std NDVI')
caxis([0.24 0.38])
cbar = colorbar('Ticks',0.24:0.02:0.38,'location','eastoutside');
ylabel(cbar,'mean NDVI')

msize = 10; lw = 2;
for i = 1:size(Dataset_all,1)
    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',16);

% saveas(gcf,'Results_figures/SmapleLocation','fig');    
saveas(gcf,['Results_figures/SmapleLocation_NDVI_',RES],'tif');    

%% Sample mean SM map

clear; close all; clc

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

cellSizeCoarse = 0.25; % in degree    
if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);

% fullPath = ['SM_',RES,'_daily_ORI.mat'];
fullPath =  ['SM_',RES,'_daily_GNE.mat'];
% fullPath = ['SM_',RES,'_daily_GBI.mat']; 
% fullPath = ['SM_',RES,'_daily_BOX.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

meanFineSM = nanmean(sm_fine,3);

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

row_start = (90-b)/cellSizeTobe;
row_end = (90-a)/cellSizeTobe-1;

col_start = (180+c)/cellSizeTobe+1;
col_end = (180+d)/cellSizeTobe;

globalMap = single(NaN(180/cellSizeTobe,360/cellSizeTobe));
globalMap(row_start:row_end,col_start:col_end) = meanFineSM;

lat = -90:cellSizeTobe:90-cellSizeTobe;
lon = -180:cellSizeTobe:180-cellSizeTobe;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[a-cellSizeTobe b+cellSizeTobe]; 
lonlim=[c-cellSizeTobe d+cellSizeTobe]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeTobe:d,...
    'PLineLocation',a:cellSizeTobe:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,globalMap);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

% colorScheme = flipud(parula(20));
colorScheme = cbrewer('div','RdYlBu',40);
colormap(colorScheme)
% caxis([0.62 0.74])
caxis([0.18 0.23])
cbar = colorbar('Ticks',0.18:0.01:0.23);
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

% msize = 20; lw = 2;
% for i = 1:size(stnIdx_toPlot,1)
%     
%     plotm(double(Dataset_all{stnIdx_toPlot(i,1), 4}),  double(Dataset_all{stnIdx_toPlot(i,1), 5}),...
%         'gs','MarkerSize', msize,'LineWidth',lw);
% %         'MarkerEdgeColor','w','MarkerFaceColor','w');       
% 
% end

msize = 20; lw = 2;
for i = 1:size(Dataset_all,1)
    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'm+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

% saveas(gcf,'Results_figures/SampleAvgSM','fig');    
% saveas(gcf,['Results_figures/SampleAvgSM_',num2str(stnIdx_toPlot(1))],'tif');    

%% Time series of sample locations

clear; close all; clc

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
load(['Results_REMEDHUS_',RES,'.mat'])

cellSizeCoarse = 0.25; % in degree    

date_list = FUN_GenDateList(2009, 2020);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_IDX = find(20100101 == date_list_selected(:,1));

a = 10;
for i = 1:size(Dataset_all,1)
    
    stn_name = Dataset_all{i, 3};    
    Row_stn_local = Dataset_all{i, 1};
    Col_stn_local = Dataset_all{i, 2};
    Lat_stn = Dataset_all{i, 4};
    Lon_stn = Dataset_all{i, 5};
    
    Row_stn_global = ceil((90-Lat_stn)/cellSizeCoarse);
    Col_stn_global = ceil((180+Lon_stn)/cellSizeCoarse);       
    
    allData = Dataset_all{i, 24};    
    
    Date = allData(:,1);    
    insitu_sm = allData(:,2);    
    coarse_sm = allData(:,3);   
    fine_sm = allData(:,4);
    
    corr_coarse = round(Dataset_all{i, 9},2);
    corr_fine = round(Dataset_all{i, 10},2);    
    
    % Partial data
    startDate = 20100101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    
    startDate_pro_idx = find(20100101 == date_list_selected(:,1));
    endDate_pro_idx = find(20111231 == date_list_selected(:,1));
    
    Date_partial = Date(startDate_pro_idx:endDate_pro_idx,1);    
    
    insitu_sm_partial = insitu_sm(startDate_pro_idx:endDate_pro_idx,1);    
    mean_insitu = nanmean(insitu_sm_partial);
    std_insitu = nanstd(insitu_sm_partial);       
    
    coarse_sm_partial = coarse_sm(startDate_pro_idx:endDate_pro_idx,1);
%     [corr_coarse, ~] = corrcoef(insitu_sm_partial, coarse_sm_partial, 'rows', 'pairwise'); 
%     corr_coarse = corr_coarse(2,1); corr_coarse = round(corr_coarse,2);
%     mean_coarse = nanmean(coarse_sm_partial);
%     std_coarse = nanstd(coarse_sm_partial);    
%     coarse_sm_partial = (coarse_sm_partial - mean_coarse).*std_insitu/std_coarse + mean_insitu;
            
    fine_sm_partial = fine_sm(startDate_pro_idx:endDate_pro_idx,1);    
%     [corr_fine, ~] = corrcoef(insitu_sm_partial, fine_sm_partial, 'rows', 'pairwise'); 
%     corr_fine = corr_fine(2,1); corr_fine = round(corr_fine,2);
%     mean_fine = nanmean(fine_sm_partial);
%     std_fine = nanstd(fine_sm_partial);
%     fine_sm_partial = (fine_sm_partial - mean_fine).*std_insitu/std_fine + mean_insitu;   
    
    
    figure('units','normalized','outerposition',[0 0 1 1]);    
    
    subplot(4,1,3:4);        
    p0 =  plot(Date_partial,insitu_sm_partial,'b-','Linewidth',0.5);     
%     idx = ~isnan(insitu_sm_partial);
%     p0 =  plot(Date_partial(idx),insitu_sm_partial(idx),'b-','Linewidth',0.5);   
    hold on
    
    p1 = scatter(Date_partial,coarse_sm_partial,a,ones(size(coarse_sm_partial)),'filles','o',...
        'MarkerEdgeColor',[215/255, 25/255, 28/255],...
        'MarkerFaceColor',[215/255, 25/255, 28/255]); 
            
    p2 = scatter(Date_partial,fine_sm_partial,a,ones(size(fine_sm_partial)),'filles','o',...
        'MarkerEdgeColor',[44/255, 123/255, 182/255],...
        'MarkerFaceColor',[44/255, 123/255, 182/255]); 
    
    hold off
    
    hleg2 = legend([p0,p1,p2],...
        ['In situ SM (',stn_name,')'],...
        ['Coarse SM (R= ',num2str(corr_coarse),')'],...%'Coarse SM',...
        ['Fine SM (R= ',num2str(corr_fine),')'],...%'Fine SM',...        
        'Location','northeast',...
        'Orientation','horizontal');
    
    set(hleg2,'Interpreter','none')    
    
%     Dates = [20100101;20100401;20100701;20101001;20101231];
%     xData = [];
%     for i = 1:size(Dates,1)
%         xData = [xData;datenum(num2str(Dates(i,1)),'yyyymmdd')];
%     end
    xData = linspace(Date_partial(1,1), Date_partial(end,1),5);
    
    xData = double(xData);
    set(gca,'XTick',xData);
    set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
    h = gca;
    set(h,'xLim',[Date_partial(1,1) Date_partial(end,1)])
    
    axis tight
    
    ylabel(['Soil Moisture (','m^3','/','m^3',')']);
    
    set(h,'YLim',[-0.05 1.05],'YColor', 'k','YTick',0:0.2:1.0)
    set(findall(gcf,'-property','FontSize'),'FontSize',14)
    
    saveas(gcf,['Results_figures/',RES,'_',stn_name],'tif');
    
end

close all