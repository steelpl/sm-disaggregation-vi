% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

%% Coarse vs fine SM

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

sz = 30;

% (1) R
x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)
cond = ones(size(y)); % dummy c

% cond = []; % condition
% for i = 1:size(Dataset_all,1)
%     
%     temp_variables1 = Dataset_all{i, 24}(:,5);
%     temp_variables2 = Dataset_all{i, 24}(:,6);
%     
%     cv1 = nanstd(temp_variables1)/nanmean(temp_variables1); % LST
%     cv2 = nanstd(temp_variables2)/nanmean(temp_variables2); % VI
%     
%     cond = [cond;Dataset_all{i, 35}];    
% end
% corrcoef(cond,y-x,'rows','pairwise')

figure; whitebg([217/255 217/255 217/255]);

h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','o')
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 1],'ylim',[0 1]);
set(gca,'Xtick',0:0.2:1.0);
set(gca,'Ytick',0:0.2:1.0);

grid on
axis square

xlabel ('R_{in situ - Coarse SM}');
ylabel ('R_{in situ - Fine SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_R_REMEDHUS_', RES];
saveas(gcf,fullPath,'tif');

% (2) RMSE
x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,12)); % rmse(in-situ, sm_fine)
cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

h1 = plot([0 1],[0 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
% h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.5],'ylim',[0 0.5]);
set(gca,'Xtick',0:0.1:0.5);
set(gca,'Ytick',0:0.1:0.5);

grid on
axis square

xlabel ('RMSE_{in situ - Coarse SM}');
ylabel ('RMSE_{in situ - Fine SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_RMSE_REMEDHUS'];
saveas(gcf,fullPath,'tif');

% (3) BIAS
x = cell2mat(Dataset_all(:,13));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,14)); % bias(in-situ, sm_fine)
% cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
% h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[-0.3 0.1],'ylim',[-0.3 0.1]);
set(gca,'Xtick',-0.3:0.1:0.1);
set(gca,'Ytick',-0.3:0.1:0.1);

grid on
axis square

xlabel ('Bias_{in situ - Coarse SM}');
ylabel ('Bias_{in situ - Fine SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_Bias_REMEDHUS'];
saveas(gcf,fullPath,'tif');

%(4) ubRMSE
x = cell2mat(Dataset_all(:,15));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,16)); % bias(in-situ, sm_fine)
% c = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
% h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0 0.14])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.2],'ylim',[0 0.2]);
set(gca,'Xtick',0:0.05:0.2);
set(gca,'Ytick',0:0.05:0.2);

grid on
axis square

xlabel ('ubRMSE_{in situ - Coarse SM}');
ylabel ('ubRMSE_{in situ - Fine SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_ubRMSE_REMEDHUS'];
saveas(gcf,fullPath,'tif');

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

lat = -90:0.25:90-0.25;
lon = -180:0.25:180-0.25;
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
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

map_data = NaN(720,1440);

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

load('global_1km_dem.mat')
DEM = imresize(A_1km,1/25);

a = 35.25; b = 44.25;
c = -10.25; d = 0.00;

ROW_start = (90-b)/0.25+1; ROW_end = (90-a)/0.25;
COL_start = (180+c)/0.25+1; COL_end = (180+d)/0.25;

DEM = DEM(ROW_start:ROW_end,COL_start:COL_end);

load('coastline_map.mat'); 

globalMap = imresize(A_1km,1/25);
globalMap = single(globalMap);
globalMap(coastline_map == 0) = NaN;

lat = -90:0.25:90-0.25;
lon = -180:0.25:180-0.25;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim=[a b]; lonlim=[c d]; 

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

saveas(gcf,['Results_figures/',RES,'_StationLocation'],'tif');    

%% Station location map with mean NDVI (coarse)

load('NDVI_COA_daily.mat')
ndvi_mean = nanmean(vi_daily,3);
ndvi_std = nanstd(vi_daily,[],3);
% 
load('coastline_map.mat'); 

globalMap = single(NaN(720,1440));

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

row_start = (90-b)/0.25;
row_end = (90-a)/0.25-1;

col_start = (180+c)/0.25+1;
col_end = (180+d)/0.25;

globalMap(row_start:row_end,col_start:col_end) = ndvi_mean;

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

colorScheme = cbrewer('seq', 'YlGn', 30);
colormap(colorScheme)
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

saveas(gcf,['Results_figures/',RES,'_StationLocation_NDVI_COA'],'tif');    

%% Station location map with mean NDVI (fine)

clear; close all; clc

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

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

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

row_start = (90-b)/cellSizeTobe;
row_end = (90-a)/cellSizeTobe-1;

col_start = (180+c)/cellSizeTobe+1;
col_end = (180+d)/cellSizeTobe;

globalMap = single(NaN(180/cellSizeTobe,360/cellSizeTobe));
globalMap(row_start:row_end,col_start:col_end) = meanFineVI;

lat = -90:cellSizeTobe:90-cellSizeTobe;
lon = -180:cellSizeTobe:180-cellSizeTobe;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim=[a-cellSizeTobe b+cellSizeTobe]; 
lonlim=[c-cellSizeTobe d+cellSizeTobe]; 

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

colorScheme = cbrewer('seq', 'YlGn', 30);
colormap(colorScheme)
caxis([0.20 0.60])
cbar = colorbar('Ticks',0.20:0.05:0.60);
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

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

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
lonlim=[c-cellSizeTobe d+cellSizeTobe]; 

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

colorScheme = cbrewer('div','RdYlBu',40);
colormap(colorScheme)
caxis([0.18 0.30])
cbar = colorbar('Ticks',0.18:0.02:0.30);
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

%% Time series of station locations

clear; close all; clc

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
load(['Results_REMEDHUS_',RES,'.mat'])

cellSizeCoarse = 0.25; % in degree    

date_list = FUN_GenDateList(2009, 2020);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

sz = 10;
for i = 1:size(Dataset_all,1)
    
    stn_name = Dataset_all{i, 3};    
    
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
%     mean_insitu = nanmean(insitu_sm_partial);
%     std_insitu = nanstd(insitu_sm_partial);       
    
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
    p0 =  plot(Date_partial,insitu_sm_partial,'g-','Linewidth',2);     
%     idx = ~isnan(insitu_sm_partial);
%     p0 =  plot(Date_partial(idx),insitu_sm_partial(idx),'b-','Linewidth',0.5);   
    hold on
    
    p1 = scatter(Date_partial,coarse_sm_partial,sz,ones(size(coarse_sm_partial)),'filles','o',...
        'MarkerEdgeColor',[215/255, 25/255, 28/255],...
        'MarkerFaceColor',[215/255, 25/255, 28/255]); 
            
    p2 = scatter(Date_partial,fine_sm_partial,sz,ones(size(fine_sm_partial)),'filles','o',...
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

%% Plotting corr-distance diagrams

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

v = 1:size(Dataset_all,1);
C = nchoosek(v,2);

corr_dist = [];
for i = 1:size(C,1)
    
    % Locations of two stations
    %     RowCol1 = [Dataset_all{C(i,1),21}, Dataset_all{C(i,1),22}];
    %     RowCol2 = [Dataset_all{C(i,2),21}, Dataset_all{C(i,2),22}];
    
    %     pt1 = [b - ((RowCol1(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
    %         c + ((RowCol1(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];
    %     pt2 = [b - ((RowCol2(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
    %         c + ((RowCol2(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];
    
    pt1 = [Dataset_all{C(i,1),4}, Dataset_all{C(i,1),5}];    
    pt2 = [Dataset_all{C(i,2),4}, Dataset_all{C(i,2),5}];
    
    [distStations,~] = distance(pt1,pt2);
    distStations = deg2km(distStations);
    
    % in-situ SM (Col no 2)
    ts1 = Dataset_all{C(i,1), 24}(:,2); ts2 = Dataset_all{C(i,2), 24}(:,2);    
    [corrObs,~] = corrcoef(ts1, ts2,'rows','pairwise');
    corrObs = corrObs(2,1);
    
    % Coarse SM (Col no 3)
    ts1 = Dataset_all{C(i,1), 24}(:,3); ts2 = Dataset_all{C(i,2), 24}(:,3);     
    [corrCoarse,~] = corrcoef(ts1, ts2,'rows','pairwise');
    corrCoarse = corrCoarse(2,1);
    
    % Disaggregated SM (Col no 4)
    ts1 = Dataset_all{C(i,1), 24}(:,4); ts2 = Dataset_all{C(i,2), 24}(:,4);    
    [corrFine,~] = corrcoef(ts1, ts2,'rows','pairwise');
    corrFine = corrFine(2,1);
    
    corr_dist = [corr_dist; distStations, corrObs,corrFine,corrCoarse];    
    
end

figure('units','normalized','outerposition',[0 0 1 1]);

p1 = scatter(corr_dist(:,1),corr_dist(:,2),'filles','d',... % In situ
    'MarkerEdgeColor',[215/255, 25/255, 28/255],...
    'MarkerFaceColor',[215/255, 25/255, 28/255]);

hold on

p2 = scatter(corr_dist(:,1),corr_dist(:,3),'filles','d',... % Coarse
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);

p3 = scatter(corr_dist(:,1),corr_dist(:,4),'filles','d',... % Fine
    'MarkerEdgeColor',[26/255, 150/255, 65/255],...
    'MarkerFaceColor',[26/255, 150/255, 65/255]);

hold off

hleg = legend([p1,p2,p3],...
    'In situ SM',...
    'CCI SM (coarse)',...    
    'Disaggregated SM (fine)',...    
    'Location','southeast',...
    'Orientation','horizontal');

set(hleg,'Interpreter','none')

axis tight
xlabel('Distance (km)');
ylabel('Correlation Coefficients');

set(gca,'YLim',[-0.05 1.05],'YColor', 'k','YTick',0:0.1:1.0)
set(findall(gcf,'-property','FontSize'),'FontSize',14)

saveas(gcf,['Results_figures/',RES,'_corr-dist'],'tif');

% Histogram
figure;
h = boxplot(corr_dist(:,2:end),'Labels',{'Obs','Fine','Coarse'});

xlabel('Types of SM')
ylabel('Correlation Coefficients')
title('Dist - Corr distribution')

saveas(gcf,['Results_figures/',RES,'_corr-dist_hist'],'tif');