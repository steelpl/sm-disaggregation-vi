% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results


%% Station location map with Rdiff

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

a = 41.00; b = 41.75; % Latitude limits
c = -5.75; d = -5.00; % Longitude limits

x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)
diffR = x - y;

grades_diff = -0.3:0.03:0.3;
colorScheme = cbrewer('div', 'RdBu', 21);

lat = a-0.25:0.25:b+0.25;
lon = c-0.25:0.25:d+0.25;
% lat = -90:0.25:90-0.25;
% lon = -180:0.25:180-0.25;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim=[a-0.125 b+0.125]; lonlim=[c-0.125 d+0.125]; 

coast = load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:0.25:d,...
    'PLineLocation',a:0.25:b,...    
    'MLabelParallel','north',...    
    'Grid','on','GColor',[1 1 1])

hold on

h = displaym(POline);
set(h,'color','k')

map_data = NaN(6,6);

pcolorm(lat,lon,map_data);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight

fsize = 12; msize = 10; lw = 1;
for i=1:size(Dataset_all,1)
    
    % To determine grades
    temp_abs = abs(diffR(i) - grades_diff);
    [~, colorIdx] = min(temp_abs); %index of closest value    
    
    h = plotm(double(Dataset_all{i,4}), double(Dataset_all{i,5}),...
        'ko','MarkerSize', msize,'LineWidth',lw);
    
    set(h,'MarkerEdgeColor',colorScheme(colorIdx,:),...
        'MarkerFaceColor',colorScheme(colorIdx,:))
    
end

hold off

colormap(colorScheme)
caxis([-0.3 0.3])
cbar = colorbar('Ticks',[-0.3:0.1:0.3]);
ylabel (cbar,['R_{in situ - Coarse SM}',' - ','R_{in situ - Fine SM}']);  

set(gca,'fontsize',fsize);
set(findall(gcf,'type','text'),'fontSize',fsize);

fullPath = ['Results_figures/',RES,'_R_diff_REMEDHUS'];
saveas(gcf,fullPath,'tif');

%% Station location map with DEM

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
load(['Results_REMEDHUS_',RES,'.mat'])

a = 36.00; b = 44.25;
c = -10.25; d = 0.00;

ROW_start = (90-b)/0.01+1; ROW_end = (90-a)/0.01;
COL_start = (180+c)/0.01+1; COL_end = (180+d)/0.01;

load('global_1km_dem.mat')
DEM = A_1km(ROW_start:ROW_end,COL_start:COL_end);
% DEM = imresize(A_1km,1/25);

mapData = single(DEM);
mapData(mapData == 0) = NaN;

lat = a-0.01:0.01:b+0.01;
lon = c-0.01:0.01:d+0.01;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim=[a b]; lonlim=[c d]; 

coast = load('coast');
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
mlabel('MLabelLocation',floor(c):2:ceil(d),'FontSize',8,'MLabelRound',-2,'MLabelParallel','south')
plabel('PLabelLocation',floor(a):2:ceil(b),'FontSize',8,'PLabelRound',-2)

h = displaym(POline);
set(h,'color','w')
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 60);
colorScheme = flipud(colorScheme);
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 2000])
cbar = colorbar('Ticks',0:500:2000,'location','northoutside');
ylabel(cbar,'Elevation (m)')

msize = 4; lw = 1;
for i = 1:size(Dataset_all,1)    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'g+','MarkerSize', msize,'LineWidth',lw,...
        'MarkerEdgeColor',[217/255 95/255 14/255]);

end

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,'_StationLocation'],'tif');    

%% Station location map with mean NDVI (coarse)

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
load(['Results_REMEDHUS_',RES,'.mat'])

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

row_start = (90-b)/0.25; row_end = (90-a)/0.25-1;
col_start = (180+c)/0.25+1;col_end = (180+d)/0.25;

load('NDVI_COA_daily.mat')
ndvi_mean = nanmean(vi_daily,3);
ndvi_std = nanstd(vi_daily,[],3);
mapData = single(NaN(720,1440));
mapData(row_start:row_end,col_start:col_end) = ndvi_std./ndvi_mean;

lat = -90:0.25:90-0.25;
lon = -180:0.25:180-0.25;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 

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

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight

colorScheme = cbrewer('seq', 'YlGn', 40);
colormap(colorScheme)
caxis([0.20 0.60])
cbar = colorbar('Ticks',0.20:0.1:0.60,'location','eastoutside');
ylabel(cbar,'CV of NDVI')

msize = 10; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end
hold off

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',16);

saveas(gcf,['Results_figures/',RES,'_StationLocation_NDVI_COA'],'tif');    

%% Station location map with mean NDVI (fine)

clear; close all; clc

RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

fullPath =  ['NDVI_',RES,'_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);
meanFineVI = nanmean(vi_fine,3);
stdFineVI = nanstd(vi_fine,[],3);

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

% row_start = (90-b)/cellSizeTobe; row_end = (90-a)/cellSizeTobe-1;
% col_start = (180+c)/cellSizeTobe+1; col_end = (180+d)/cellSizeTobe;
% 
% mapData = single(NaN(180/cellSizeTobe,360/cellSizeTobe));
% mapData(row_start:row_end,col_start:col_end) = stdFineVI./meanFineVI;

mapData = meanFineVI;

lat = a:cellSizeTobe:b;
lon = c:cellSizeTobe:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-cellSizeTobe b+cellSizeTobe]; lonlim = [c-cellSizeTobe d+cellSizeTobe]; 

% coast = load('coast');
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

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

colorScheme = cbrewer('seq', 'YlGn', 30);
colormap(colorScheme)
caxis([0.20 0.60])
cbar = colorbar('Ticks',0.20:0.05:0.60);
% ylabel(cbar,'CV of NDVI')
ylabel(cbar,['Mean NDVI (','m^{3}','/','m^{3}',')'])

msize = 20; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end
hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,'_StationLocation_NDVI_FINE'],'tif');    

%% Station location map with mean SM (fine)

clear; close all; clc

RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

% fullPath = ['SM_',RES,'_daily_ORI.mat'];
% fullPath =  ['SM_',RES,'_daily_GNE.mat'];
fullPath = ['SM_',RES,'_daily_GBI.mat']; 
% fullPath = ['SM_',RES,'_daily_BOX.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

meanFineSM = nanmean(sm_fine,3);

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

% row_start = (90-b)/cellSizeTobe; row_end = (90-a)/cellSizeTobe-1;
% col_start = (180+c)/cellSizeTobe+1; col_end = (180+d)/cellSizeTobe;
% 
% mapData = single(NaN(180/cellSizeTobe,360/cellSizeTobe));
% mapData(row_start:row_end,col_start:col_end) = meanFineSM;

mapData = meanFineSM;

lat = a:cellSizeTobe:b;
lon = c:cellSizeTobe:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-cellSizeTobe b+cellSizeTobe]; lonlim = [c-cellSizeTobe d+cellSizeTobe]; 

% coast=load('coast');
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

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

colorScheme = cbrewer('div','RdYlBu',40);
colormap(colorScheme)
% caxis([0.18 0.30])
cbar = colorbar;%('Ticks',0.18:0.02:0.30);
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

msize = 20; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'g+','MarkerSize', msize,'LineWidth',lw);       

end
hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,'_StationLocation_SM_FINE'],'tif');    

%% Station location map with mean SM (grid vs. point)

clear; close all; clc

RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

coeff_all = [];
for i = 1:size(Dataset_all,1)    
    
    mean_insituSM = nanmean(Dataset_all{i, 24}(:,2));
    std_insituSM = nanstd(Dataset_all{i, 24}(:,2));
    CV_insituSM = std_insituSM/mean_insituSM;   
    
    coeff_all = [coeff_all;mean_insituSM];

end
grades_coeff = min(coeff_all):0.02:max(coeff_all);
colorPoint = cbrewer('seq', 'Greens', size(grades_coeff,2));

% fullPath = ['SM_',RES,'_daily_ORI.mat'];
% fullPath =  ['SM_',RES,'_daily_GNE.mat'];
fullPath = ['SM_',RES,'_daily_GBI.mat']; 
% fullPath = ['SM_',RES,'_daily_BOX.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

meanFineSM = nanmean(sm_fine,3);
stdFineSM = nanstd(sm_fine,[],3);
CVFineSM = stdFineSM./meanFineSM;
mapData = meanFineSM;

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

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

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:0.25:d,...
    'PLineLocation',a:0.25:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

colorBack = cbrewer('div','RdYlBu',40);
colormap(colorBack)
% caxis([0.18 0.30])
cbar = colorbar;%('Ticks',0.18:0.02:0.30);
% ylabel(cbar,'CV of SM')
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

msize = 5; lw = 1;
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

saveas(gcf,['Results_figures/',RES,'_StationLocation_SM_2_FINE'],'tif');    