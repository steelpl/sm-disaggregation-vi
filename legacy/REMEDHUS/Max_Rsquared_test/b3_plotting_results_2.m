% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
CNT = [];% '_USA'; % '_CONST', '_USA', or []

TYP = 'ORI'; % 'ORI', 'GNE', 'GBI', 'BOX', 'TEST', 'JFL'

load(['Results_REMEDHUS_',RES,CNT,'.mat'])

cellSizeCoarse = 0.25; % in degree    
if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

a = 41.00; b = 41.75; % Latitude limits
c = -5.75; d = -5.00; % Longitude limits

%% Station location map with Metrics

close all; clc

metName_full = 'G_down';
metName_short = 'G_down';
metCol = 17;
MTR = cell2mat(Dataset_all(:,metCol));

minMTR = nanmin(MTR);
maxMTR = nanmax(MTR);
stepSize = (maxMTR-minMTR)/20;
grades_met = minMTR:stepSize:maxMTR;
colorScheme = cbrewer('div', 'RdYlBu', size(grades_met,2));

lat = a:cellSizeCoarse:b;
lon = c:cellSizeCoarse:d;
[lon, lat] = meshgrid(lon,lat);
lat = flipud(lat);

latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);   

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

map_data = NaN(3,3);

pcolorm(lat,lon,map_data);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:cellSizeCoarse:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:cellSizeCoarse:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight

msize = 5; lw = 1;
for i=1:size(Dataset_all,1)
    
    % To determine grades
    temp_abs = abs(MTR(i) - grades_met);
    [~, colorIdx] = min(temp_abs); %index of closest value    
    
    h = plotm(double(Dataset_all{i,4}), double(Dataset_all{i,5}),...
        'ko','MarkerSize', msize,'LineWidth',lw);
    
    set(h,'MarkerEdgeColor',colorScheme(colorIdx,:),...
        'MarkerFaceColor',colorScheme(colorIdx,:))
    
end

hold off

caxis([minMTR maxMTR])

cbar = colorbar;%('Ticks',[-0.3:0.1:0.3]);
colormap(colorScheme)

ylabel (cbar,metName_full,'interprete','none');  
% ylabel (cbar,['R_{in situ - Coarse SM}',' - ','R_{in situ - Fine SM}']);  

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

fullPath = ['Results_figures/',RES,CNT,'_Location_',metName_short];
saveas(gcf,fullPath,'tif');

%% Station location map with DEM_continental

close all; clc

aDEM = 36.00; bDEM = 44.25;
cDEM = -10.25; dDEM = 0.00;

ROW_start = (90-bDEM)/0.01+1; ROW_end = (90-aDEM)/0.01;
COL_start = (180+cDEM)/0.01+1; COL_end = (180+dDEM)/0.01;

load('global_1km_dem.mat')
DEM = A_1km(ROW_start:ROW_end,COL_start:COL_end);
% DEM = imresize(A_1km,1/25);

mapData = single(DEM);
mapData(mapData == 0) = -9999;

lat = aDEM-0.01:0.01:bDEM+0.01;
lon = cDEM-0.01:0.01:dDEM+0.01;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

% latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 
latlim=[aDEM bDEM]; lonlim=[cDEM dDEM]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',floor(c):2:ceil(d),...
    'PLineLocation',floor(a):2:ceil(b),...    
    'MLabelParallel','north',...    
     'Grid','on','GColor',[254/255 196/255 79/255])
hold on

pcolorm(lat,lon,mapData);

framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',floor(cDEM):2:ceil(dDEM),'FontSize',8,'MLabelRound',-2,'MLabelParallel','south')
plabel('PLabelLocation',floor(aDEM):2:ceil(bDEM),'FontSize',8,'PLabelRound',-2)

% h = displaym(POline);
% set(h,'color',[255/255,237/255,160/255])
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 1000);
colorScheme = flipud(colorScheme);
colorScheme(1,:) = [1 1 1];
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 2000])
cbar = colorbar('Ticks',0:500:2000,'location','northoutside');
ylabel(cbar,'Elevation (m)')

msize = 4; lw = 0.5;
for i = 1:size(Dataset_all,1)    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'r+','MarkerSize', msize,'LineWidth',lw);
    
%     plotm(tempLat, tempLon,...
%         'g+','MarkerSize', msize,'LineWidth',lw,...
%         'MarkerEdgeColor',[217/255 95/255 14/255]);

end

hold off

scaleruler('units','km')
setm(handlem('scaleruler1'), ...           
    'MajorTick', 0:100:200,...        
    'TickDir', 'down',...
    'MajorTickLength', 5);

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,CNT,'_Location_DEM_CON'],'tif');    

%% Station location map with DEM_local

close all; clc

ROW_start = (90-b)/0.01+1; ROW_end = (90-a)/0.01;
COL_start = (180+c)/0.01+1; COL_end = (180+d)/0.01;

load('global_1km_dem.mat')
DEM = A_1km(ROW_start:ROW_end,COL_start:COL_end);
% DEM = imresize(A_1km,1/25);

mapData = single(DEM);
mapData(mapData == 0) = NaN;

lat = a:0.01:b;
lon = c:0.01:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 
% latlim=[aDEM bDEM]; lonlim=[cDEM dDEM]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on','GColor',[255/255 255/255 255/255])
hold on

pcolorm(lat,lon,mapData);

framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c+cellSizeCoarse:cellSizeCoarse:d-cellSizeCoarse,'FontSize',8,'MLabelRound',-2,'MLabelParallel','north')
plabel('PLabelLocation',a+cellSizeCoarse:cellSizeCoarse:b-cellSizeCoarse,'FontSize',8,'PLabelRound',-2)

h = displaym(POline);
set(h,'color','w')
axis off
axis tight
axis square

colorScheme = cbrewer('seq', 'YlGnBu', 60);
colorScheme = flipud(colorScheme);
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([600 900])
cbar = colorbar('Ticks',600:50:900,'location','northoutside');
ylabel(cbar,'Elevation (m)')

msize = 15; lw = 2;
for i = 1:size(Dataset_all,1)    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'r+','MarkerSize', msize,'LineWidth',lw);
    
%     plotm(tempLat, tempLon,...
%         'gd','MarkerSize', msize,'LineWidth',lw,...
%         'MarkerFaceColor',[0/255 255/255 0/255],...
%         'MarkerEdgeColor',[255/255 0/255 0/255]);

end

hold off

scaleruler('units','km')
setm(handlem('scaleruler1'), ...           
    'MajorTick', 0:10:20,...        
    'TickDir', 'down');

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,CNT,'_Location_DEM_LOC'],'tif');    

%% Station location map with mean NDVI (coarse)

close all; clc

% row_start = (90-b)/cellSizeCoarse; row_end = (90-a)/cellSizeCoarse-1;
% col_start = (180+c)/cellSizeCoarse+1;col_end = (180+d)/cellSizeCoarse;

fullPath = 'NDVI_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

meanCoarseVI = nanmean(vi_coarse,3);
stdCoarseVI = nanstd(vi_coarse,[],3);
CVCoarseVI = stdCoarseVI./meanCoarseVI;
mapData = meanCoarseVI;

lat = a:cellSizeCoarse:b;
lon = c:cellSizeCoarse:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:cellSizeCoarse:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:cellSizeCoarse:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight

colorScheme = cbrewer('seq', 'YlGn', 40);
colormap(colorScheme)
% caxis([0.20 0.60])
cbar = colorbar;%('Ticks',0.20:0.1:0.60,'location','eastoutside');
% ylabel(cbar,'CV of NDVI')
ylabel(cbar,'Mean NDVI')

msize = 10; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end
hold off

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',16);

saveas(gcf,['Results_figures/',RES,CNT,'_Location_NDVI_COA'],'tif');    

%% Station location map with mean NDVI (fine)
close all; clc

fullPath =  ['NDVI_',RES,'_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);

meanFineVI = nanmean(vi_fine,3);
stdFineVI = nanstd(vi_fine,[],3);
CVFineVI = stdFineVI./meanFineVI;
mapData = meanFineVI;

lat = a:cellSizeTobe:b;
lon = c:cellSizeTobe:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-cellSizeTobe b+cellSizeTobe]; lonlim = [c-cellSizeTobe d+cellSizeTobe]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:cellSizeCoarse:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:cellSizeCoarse:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

colorScheme = cbrewer('seq', 'YlGn', 30);
colormap(colorScheme)
% caxis([0.20 0.60])
cbar = colorbar;%('Ticks',0.20:0.05:0.60);
% ylabel(cbar,'CV of NDVI')
ylabel(cbar,'Mean NDVI')

msize = 10; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end
hold off

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',16);

saveas(gcf,['Results_figures/',RES,CNT,'_Location_NDVI_FINE'],'tif');    

%% Station location map with mean SM (coarse)

close all; clc

fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

meanCoarseSM = nanmean(sm_coarse,3);
stdCoarseSM = nanstd(sm_coarse,[],3);
CVCoarseSM = stdCoarseSM./meanCoarseSM;
mapData = meanCoarseSM;

lat = a:cellSizeCoarse:b;
lon = c:cellSizeCoarse:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:cellSizeCoarse:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:cellSizeCoarse:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight

colorScheme = cbrewer('div','RdYlBu',40);
% colorScheme = cbrewer('seq','Blues',40);
colormap(colorScheme)
% caxis([0.20 0.60])
cbar = colorbar;%('Ticks',0.20:0.1:0.60,'location','eastoutside');
% ylabel(cbar,'CV of NDVI')
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

msize = 10; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'g+','MarkerSize', msize,'LineWidth',lw);       

end
hold off

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',16);

saveas(gcf,['Results_figures/',RES,CNT,'_Location_SM_COA'],'tif');    

%% Station location map with mean SM (fine)

close all; clc

fullPath = ['SM_',RES,'_daily_',TYP,'.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

meanFineSM = nanmean(sm_fine,3);
stdFineSM = nanstd(sm_fine,[],3);
CVFineSM = stdFineSM./meanFineSM;
mapData = meanFineSM;

% row_start = (90-b)/cellSizeTobe; row_end = (90-a)/cellSizeTobe-1;
% col_start = (180+c)/cellSizeTobe+1; col_end = (180+d)/cellSizeTobe;
% 
% mapData = single(NaN(180/cellSizeTobe,360/cellSizeTobe));
% mapData(row_start:row_end,col_start:col_end) = meanFineSM;

lat = a:cellSizeTobe:b;
lon = c:cellSizeTobe:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-cellSizeTobe b+cellSizeTobe]; lonlim = [c-cellSizeTobe d+cellSizeTobe]; 

% coast=load('coast');
load worldlo

figure%;('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:cellSizeCoarse:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:cellSizeCoarse:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

colorScheme = cbrewer('div','RdYlBu',40);
colormap(colorScheme)
% caxis([0.18 0.30])
cbar = colorbar;%('Ticks',0.18:0.02:0.30);
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

msize = 10; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'g+','MarkerSize', msize,'LineWidth',lw);       

end
hold off

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',16);

saveas(gcf,['Results_figures/',RES,CNT,'_Location_SM_FINE'],'tif');    

%% Station location map with mean SM (grid vs. point)

close all; clc

coeff_all = [];
for i = 1:size(Dataset_all,1)        
    mean_insituSM = nanmean(Dataset_all{i, 34}(:,2));
    std_insituSM = nanstd(Dataset_all{i, 34}(:,2));
    CV_insituSM = std_insituSM/mean_insituSM;   
    
    coeff_all = [coeff_all;mean_insituSM];

end
grades_coeff = min(coeff_all):0.02:max(coeff_all);
colorPoint = cbrewer('seq', 'Greens', size(grades_coeff,2));

fullPath = ['SM_',RES,'_daily_',TYP,'.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

meanFineSM = nanmean(sm_fine,3);
stdFineSM = nanstd(sm_fine,[],3);
CVFineSM = stdFineSM./meanFineSM;
mapData = meanFineSM;

lat = a:cellSizeTobe:b;
lon = c:cellSizeTobe:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-cellSizeTobe b+cellSizeTobe]; lonlim = [c-cellSizeTobe d+cellSizeTobe]; 

% coast=load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:cellSizeCoarse:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:cellSizeCoarse:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

colorBack = cbrewer('div','RdYlBu',40);
colormap(colorBack)
% caxis([0.18 0.30])
cbar = colorbar;%('Ticks',0.18:0.02:0.30);
% ylabel(cbar,'CV of SM')
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

msize = 7; lw = 0.5;
for i = 1:size(Dataset_all,1)            
    % To determine grades
    temp_abs = abs(coeff_all(i,1) - grades_coeff);
    [~, colorIdx] = min(temp_abs); %index of closest value    
    
    h = plotm(double(Dataset_all{i,4}), double(Dataset_all{i,5}),...
        'ko','MarkerSize', msize,'LineWidth',lw);
    
    set(h,'MarkerEdgeColor','k',...
        'MarkerFaceColor',colorPoint(colorIdx,:))

end
hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,CNT,'_Location_SM_FINE_2'],'tif');    