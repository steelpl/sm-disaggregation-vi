% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_',RES,'.mat'])

cellSizeCoarse = 0.25; % in degree    
if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

a = 24.25; b = 49.50; % Latitude boundary
c = -125.00; d = -66.75; % Longitude boundary

%% Station location map with Metrics

close all; clc

metName_full = 'Rdiff';
metName_short = 'Rdiff';
metCol = 10;
MTR = cell2mat(Dataset_all(:,10))-cell2mat(Dataset_all(:,9));

minMTR = nanmin(MTR);
maxMTR = nanmax(MTR);
stepSize = (maxMTR-minMTR)/20;
grades_met = minMTR:stepSize:maxMTR;
colorScheme = cbrewer('div', 'RdYlBu', size(grades_met,2));

lat = a-cellSizeCoarse:cellSizeCoarse:b+cellSizeCoarse;
lon = c-cellSizeCoarse:cellSizeCoarse:d+cellSizeCoarse;
[lon, lat] = meshgrid(lon,lat);
lat = flipud(lat);
latlim=[a-0.125 b+0.125]; lonlim=[c-0.125 d+0.125]; 

% coast = load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',ceil(c):5:floor(d),...
    'PLineLocation',ceil(a):5:floor(b),...    
    'MLabelParallel','north',...    
    'Grid','on','GColor',[1 1 1])

hold on

h = displaym(POline);
set(h,'color','k')

map_data = NaN(101,233);

pcolorm(lat,lon,map_data);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',ceil(c):10:floor(d),'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',ceil(a):10:floor(b),'FontSize',8,'PLabelRound',-2)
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

fullPath = ['Results_figures/',RES,'_Location_',metName_short];
saveas(gcf,fullPath,'tif');

%% Station location map with DEM

close all; clc

aDEM = 24.25; bDEM = 49.50; % Latitude boundary
cDEM = -125.00; dDEM = -66.75; % Longitude boundary

ROW_start = (90-bDEM)/0.05+1; ROW_end = (90-aDEM)/0.05;
COL_start = (180+cDEM)/0.05+1; COL_end = (180+dDEM)/0.05;

load('global_1km_dem.mat')
DEM = imresize(A_1km,1/5);
DEM = DEM(ROW_start:ROW_end,COL_start:COL_end);

mapData = single(DEM);
mapData(mapData == 0) = -9999;

lat = aDEM-0.05:0.05:bDEM;
lon = cDEM-0.05:0.05:dDEM;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim=[aDEM bDEM]; lonlim=[cDEM dDEM]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',ceil(cDEM):5:floor(dDEM),...
    'PLineLocation',ceil(aDEM):5:floor(bDEM),...    
    'MLabelParallel','north',...    
     'Grid','on','GColor',[254/255 196/255 79/255])
hold on

pcolorm(lat,lon,mapData);

framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',floor(cDEM):10:ceil(dDEM),'FontSize',8,'MLabelRound',-2,'MLabelParallel','south')
plabel('PLabelLocation',floor(aDEM):10:ceil(bDEM),'FontSize',8,'PLabelRound',-2)

% h = displaym(POline);
% set(h,'color','w')
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 1000);
colorScheme = flipud(colorScheme);
colorScheme(1,:) = [1 1 1];
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 4000])
cbar = colorbar('Ticks',0:1000:4000,'location','northoutside');
ylabel(cbar,'Elevation (m)')

msize = 6; lw = 1.5;
for i = 1:size(Dataset_all,1)    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'r+','MarkerSize', msize,'LineWidth',lw);%,...
%         'MarkerEdgeColor',[217/255 95/255 14/255]);

end

hold off

scaleruler('units','km')
setm(handlem('scaleruler1'), ...           
    'MajorTick', 0:500:500,...        
    'TickDir', 'down',...
    'MajorTickLength', 50);



set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,'_Location_DEM'],'tif');    


%% Station location map with DEM with climate zone

close all; clc

% (1) To load KG classification
[CC, GR] = geotiffread('wcs_25.tiff');
[CC_original, ~] = geotiffread('wcs_25.tiff');

% A = 1:3; % 1
% BW = 4:5; % 2
% BS = 6:7; % 3
% Cs = 8:10; % 4
% Cw = 11:13; % 5
% Cf = 14:16; % 6
% Ds = 17:20; % 7
% Dw = 21:24; % 8
% Df = 25:28; % 9
% E = 29:30;% 10

% CC(ismember(CC, A)) = 101; CC(ismember(CC, BW)) = 102;
% CC(ismember(CC, BS)) = 103; CC(ismember(CC, Cs)) = 104;
% CC(ismember(CC, Cw)) = 105; CC(ismember(CC, Cf)) = 106;
% CC(ismember(CC, Ds)) = 107; CC(ismember(CC, Dw)) = 108;
% CC(ismember(CC, Df)) = 109; CC(ismember(CC, E)) = 110;

A = 1:3; % 1 : tropical
B = 4:7; % 2 : arid
C = 8:16; % 3 : temperate
D = 17:28; % 4 : cold
E = 29:30;% 5 : polar

CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
CC(ismember(CC, E)) = 105;

CC = CC - 100;

a = 24.25; b = 49.50; % Latitude boundary
c = -125.00; d = -66.75; % Longitude boundary

ROW_start = (90-b)/0.25+1; ROW_end = (90-a)/0.25;
COL_start = (180+c)/0.25+1; COL_end = (180+d)/0.25;

CC_crop = CC(ROW_start:ROW_end, COL_start:COL_end);
CC_original_crop = CC_original(ROW_start:ROW_end, COL_start:COL_end);

aDEM = 24.25; bDEM = 49.50; % Latitude boundary
cDEM = -125.00; dDEM = -66.75; % Longitude boundary

ROW_start = (90-bDEM)/0.05+1; ROW_end = (90-aDEM)/0.05;
COL_start = (180+cDEM)/0.05+1; COL_end = (180+dDEM)/0.05;

load('global_1km_dem.mat')
DEM = imresize(A_1km,1/5);
DEM = DEM(ROW_start:ROW_end,COL_start:COL_end);

mapData = single(DEM);
mapData(mapData == 0) = -9999;

lat = aDEM-0.05:0.05:bDEM;
lon = cDEM-0.05:0.05:dDEM;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim=[aDEM bDEM]; lonlim=[cDEM dDEM]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',ceil(cDEM):5:floor(dDEM),...
    'PLineLocation',ceil(aDEM):5:floor(bDEM),...    
    'MLabelParallel','north',...    
     'Grid','on','GColor',[254/255 196/255 79/255])
hold on

pcolorm(lat,lon,mapData);

framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',floor(cDEM):10:ceil(dDEM),'FontSize',8,'MLabelRound',-2,'MLabelParallel','south')
plabel('PLabelLocation',floor(aDEM):10:ceil(bDEM),'FontSize',8,'PLabelRound',-2)

% h = displaym(POline);
% set(h,'color','w')
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 1000);
colorScheme = flipud(colorScheme);
colorScheme(1,:) = [1 1 1];
% colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0 4000])
cbar = colorbar('Ticks',0:1000:4000,'location','northoutside');
ylabel(cbar,'Elevation (m)')

msize = 6; lw = 1.5;
for i = 32%1:size(Dataset_all,1)    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    ROW = ceil((bDEM - tempLat)/0.25);
    COL = ceil((tempLon - cDEM)/0.25);
    
    temp_CC = CC_crop(ROW,COL);
    
    if temp_CC == 2 % Arid
        
        plotm(tempLat, tempLon,...
        'm+','MarkerSize', msize,'LineWidth',lw);%,...
%         'MarkerEdgeColor',[217/255 95/255 14/255]);
        
    elseif temp_CC == 3 % Temperate
        
        plotm(tempLat, tempLon,...
        'g+','MarkerSize', msize,'LineWidth',lw);%,...
%         'MarkerEdgeColor',[217/255 95/255 14/255]);
        
    elseif temp_CC == 4 % Cold
        
        plotm(tempLat, tempLon,...
        'c+','MarkerSize', msize,'LineWidth',lw);%,...
%         'MarkerEdgeColor',[217/255 95/255 14/255]);
        
    end    

end

hold off

scaleruler('units','km')
setm(handlem('scaleruler1'), ...           
    'MajorTick', 0:500:500,...        
    'TickDir', 'down',...
    'MajorTickLength', 50);



set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

% saveas(gcf,['Results_figures/',RES,'_Location_DEM_2'],'tif');    