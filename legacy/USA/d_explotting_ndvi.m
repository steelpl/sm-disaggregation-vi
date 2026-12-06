clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const40.mat')

load('Results_datasets\R_LPRM_NDVI_VTCI_GRID.mat')
% maxR = R_all(:,:,43);
[maxR,maxIdx] = max(R_all, [],3);

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

maxR(tc >10 | wf >10 | coastline_map~= 1) = NaN;
globalMap = single(NaN*ones(720,1440));
globalMap(163:263,221:453) = maxR;

lat=[-89.875:0.25:90];
lon=[-179.875:0.25:180];
[lon lat]=meshgrid(lon,lat);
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
mlabel('MLabelLocation',[-180:20:180],'FontSize',8)
plabel('PLabelLocation',[-90:10:90],'FontSize',8)
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 20);
colormap(colorScheme)
caxis([-1 1])
cbar = colorbar('Ticks',[-0.8:0.4:0.8]);
ylabel(cbar,'Max. R b/w avg. SM and VTCI')


msize = 10; lw = 2;
no_stations = length(Dataset_all);
no_stn_network=[];
for i=1:no_stations
    
    plotm(Dataset_all{i,4}, Dataset_all{i,5},...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',20)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/maxRwVTCI','fig');    
saveas(gcf,'Results_figures/maxRwVTCI','tif');    



clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const40_1.mat')
load('Results_datasets\Rsquared_LPRM_NDVI_new.mat')

% maxR = R_all(:,:,43);
[maxRsqrt,maxIdx] = max(Rsquared_all, [],3);

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

maxRsqrt(tc >10 | wf >10 | coastline_map~= 1) = NaN;
maxIdx(isnan(maxRsqrt)) = NaN;

mean_maxRsqrt = nanmean(maxRsqrt(:));
std_maxRsqrt = nanstd(maxRsqrt(:));
quantile_maxRsqrt = quantile(maxRsqrt(:),[0.25 0.50 0.75]) 
noData_maxRsqrt = sum(~isnan(maxRsqrt(:)));
noData_maxRsqrt3 = sum(maxRsqrt(:)>0.6);
percent3 = noData_maxRsqrt3/noData_maxRsqrt;
SEM_maxRqrt = nanstd(maxRsqrt(:))/sqrt(noData_maxRsqrt); % Standard Error
ts_maxRqrt = tinv([0.025  0.975],noData_maxRsqrt-1);      % T-Score
CI_maxRqrt = mean_maxRsqrt + ts_maxRqrt*SEM_maxRqrt;    % Confidence Intervals

% Histogram of maxR
h_maxRsqrt = histogram(maxRsqrt(:),100,...
    'EdgeColor','k','FaceColor','k');
hold on
p1 = plot([mean_maxRsqrt, mean_maxRsqrt], [0, 10],'r-','Linewidth',2);
% plot([quantile_maxR(1,1), quantile_maxR(1,1)], [0, 300],'b-')
% plot([quantile_maxR(1,2), quantile_maxR(1,2)], [0, 300],'b-')
% plot([quantile_maxR(1,3), quantile_maxR(1,3)], [0, 300],'b-')
hold off

xlabel ('Max. R_{avg SM-NDVI}');
ylabel ('Number of grid cells');

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',20)

hleg = legend(p1,['Mean of max. R (',num2str(round(mean_maxRsqrt,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Interpreter', 'none','Location','northeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/histogramMaxR','fig');    
saveas(gcf,'Results_figures/histogramMaxR','tif');    

mean_maxIdx = nanmean(maxIdx(:));
std_maxIdx = nanstd(maxIdx(:));
noData_maxIdx = sum(~isnan(maxIdx(:)));
SEM_maxIdx = nanstd(maxIdx(:))/sqrt(noData_maxIdx); % Standard Error
ts_maxIdx = tinv([0.025  0.975],noData_maxIdx-1);      % T-Score
CI_maxIdx = mean_maxIdx + ts_maxIdx*SEM_maxIdx;    % Confidence Intervals
h_maxIdx = histogram(maxIdx(:))

k = 1;
all_data = [];
for row = 1:101
    tic
    for col = 1:233
        if coastline_map(row,col) == 1 &&...
                tc(row,col) <= 10 && wf(row,col) <= 10
            
            tempRsqrt = Rsquared_all(row,col,:);  tempRsqrt = tempRsqrt(:);                        
            all_data = [all_data,tempRsqrt];
            
            k = k+1;
        end
        
    end
    toc
end

% load('allMaxR_coarse.mat')
all_data = [];
for i = 1:size(Dataset_all,1)
    
    ROW = Dataset_all{i, 1};
    COL = Dataset_all{i, 2};
    
    tempRsqrt = Rsquared_all(ROW,COL,:);  tempRsqrt = tempRsqrt(:);
    tempRsqrt = smooth(tempRsqrt,0.2,'rloess');
%     plot(tempR,'k.','MarkerSize',0.1);
%     
%     if i ==1
%         hold on
%     end
    
    all_data = [all_data,tempRsqrt];
    
end

all_CI = [];
for i = 1:size(all_data,1)
    
    tempMean = nanmean(all_data(i,:));
    tempStd = nanstd(all_data(i,:));
    tempNoData = sum(~isnan(all_data(i,:)));
    tempSEM = tempStd/sqrt(tempNoData); % Standard Error
    tempTs = tinv([0.025  0.975],tempNoData-1);      % T-Score
    tempCI = tempMean + tempTs*tempSEM;    % Confidence Intervals
    
    all_CI = [all_CI;tempCI];
    
end

averageR = nanmean(all_data,2);
figure
plot(all_data,'k.','MarkerSize',0.1);
hold on
p2 = plot(averageR,'r-','LineWidth',1);
p3 = plot(all_CI(:,1),'m--','LineWidth',1);
p4 =  plot(all_CI(:,2),'m--','LineWidth',1);
[a,b] = max(averageR);
p5 = plot(b,a,'b+','LineWidth',2,'MarkerSize',10);
hold off

set(gca,'xlim',[0 100],'ylim',[0 0.8]);
set(gca,'Xtick',0:20:100);
set(gca,'Ytick',0:0.2:0.8);
grid on
axis square

xlabel ('Window size (n, days)');
ylabel ('R_{avg SM-NDVI}');

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',20)

hleg = legend([p2,p3,p5],...    
    'Average curve','95% CI',['Average n (',num2str(b),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Interpreter', 'none','Location','southeast',...
    'fontSize',10);

saveas(gcf,'Results_figures/nRCurve','fig');    
saveas(gcf,'Results_figures/nRCurve','tif');    
    
%         saveas(gcf,[outputFolder,'/',Dataset_all{i, 3}],'tif');



clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const40.mat')
% load('LPRM_raw.mat')
% meanSM = nanmean(sm, 3); meanSM = meanSM/100;
load('global_1km_dem.mat')
DEM = imresize(A_1km,1/25);
DEM = DEM(163:263,221:453);


load('coastline_map.mat'); % coastline_map = coastline_map(163:263,221:453);
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);

% meanSM(tc >10 | wf >10 | coastline_map~= 1) = NaN;
% globalMap = single(NaN*ones(720,1440));
% globalMap(163:263,221:453) = meanSM;
globalMap = imresize(A_1km,1/25);
globalMap = single(globalMap);
globalMap(coastline_map == 0) = NaN;

lat=[-89.875:0.25:90];
lon=[-179.875:0.25:180];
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

msize = 20; lw = 2;
for i = 86:88%1:no_stations
    
    plotm(Dataset_all{i,4}, Dataset_all{i,5},...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',15);
set(findall(gcf,'-property','FontSize'),'FontSize',15)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/SampleLocation','fig');    
saveas(gcf,'Results_figures/SampleLocation','tif');    



clear; close all; clc

load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const40.mat')
load('MED_SM_LPRM_NDVI_MEM_VTCI_GRID_const40\ROW_59_COL_154.mat')
meanFineSM = nanmean(DataSet{1, 18},3);
r_start = DataSet{1, 8};
c_start = DataSet{1, 9};
noCells = 25;

globalMap = single(NaN*ones(2525,5825));
globalMap(r_start:r_start+noCells-1,c_start:c_start+noCells-1) = meanFineSM;

lat = 24.25:0.01:49.50;
lon = -125:0.01:-66.75;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);
latlim=[33 36]; lonlim=[-88 -85]; % you can change this latlim and lonlim to define the window you want to show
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
mlabel('MLabelLocation',-87:1:-86,'FontSize',8)
plabel('PLabelLocation',34:1:35,'FontSize',8)
axis off
axis tight
axis square

colorScheme = flipud(parula(30));
colormap(colorScheme)
caxis([0.35 0.50])
cbar = colorbar('Ticks',0.35:0.05:0.50);
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])


msize = 20; lw = 2;
no_stations = length(Dataset_all);
no_stn_network=[];
for i=86:88%1:no_stations
    
    plotm(Dataset_all{i,4}, Dataset_all{i,5},...
        'r+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',20)
set(cbar,'fontsize',15);

saveas(gcf,'Results_figures/Smaple','fig');    
saveas(gcf,'Results_figures/Sample','tif');    



clear; close all; clc

load('MED_SM_LPRM_NDVI_MEM_VTCI_GRID_const40\ROW_59_COL_154.mat')
load('TRMM.mat')

Row_stn = DataSet{1, 4};
Col_stn = DataSet{1, 5};

p_stn = p(Row_stn,Col_stn,:); p_stn = p_stn(:);

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(20130101 == date_list_selected(:,1));
endDate_pro_idx = find(20151231 == date_list_selected(:,1));

p_stn(1:startDate_pro_idx-1) = [];

for i = 1:size(DataSet,1)  
    
    stn_name = DataSet{i, 1};
    
    allData = DataSet{i, 17};
    Date = allData(:,1);
    
    insitu_sm = allData(:,2);
    mean_insitu = nanmean(insitu_sm);
    std_insitu = nanstd(insitu_sm);
    insitu_sm = smoothn(insitu_sm,10^-6);
    
    coarse_sm = allData(:,3);
    mean_coarse = nanmean(coarse_sm);
    std_coarse = nanstd(coarse_sm);    
%     coarse_sm = (coarse_sm - mean_coarse).*std_insitu/std_coarse + mean_insitu;
%     coarse_sm = smoothn(coarse_sm,10^-6);
    corr_coarse = round(DataSet{i, 15},2);
    idx=find(~isnan(coarse_sm));
    coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
    
    fine_sm = allData(:,4);    
    mean_fine = nanmean(fine_sm);
    std_fine = nanstd(fine_sm);
%     fine_sm = (fine_sm - mean_fine).*std_insitu/std_fine + mean_insitu;
%     fine_sm = smoothn(fine_sm,10^-6);
    corr_fine = round(DataSet{i, 16},2);
    idx=find(~isnan(fine_sm));
    fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');

    figure('units','normalized','outerposition',[0 0 1 1]);
    subplot(4,1,1);
    bar(Date,p_stn,2,'k');
    axis tight
    h1 = gca;
    set(h1,'YLim',[0 100],'YTick',[0:50:100],...
        'XTick',[],'XTickLabel',[],'Ydir','reverse')
    ylabel(h1,'P (mm)');
    
    subplot(4,1,3:4);    
    p1 = plot(Date(~isnan(coarse_sm)),coarse_sm(~isnan(coarse_sm)),'b--','Linewidth',0.1);
    hold on        
    p2 = plot(Date(~isnan(fine_sm)),fine_sm(~isnan(fine_sm)),'r-','Linewidth',0.5);
    hold off
    
    hleg1 = legend([p1,p2],...
        ['Coarse SM (R= ',num2str(corr_coarse),')'],...
        ['Fine SM (R= ',num2str(corr_fine),')'],...
        'Location','northeast',...
        'Orientation','vertical');
    
    xData = linspace(Date(1,1), Date(end,1),9);
    xData = double(xData);
    set(gca,'XTick',xData);
    set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));
    axis tight
    
    ylabel(['Soil Moisture (','m^3','/','m^3',')']);
    ylim([0 1])
    
    set(findall(gcf,'-property','FontSize'),'FontSize',15)
    
    saveas(gcf,['Results_figures/',stn_name],'fig');
    saveas(gcf,['Results_figures/',stn_name],'tif');    
    
end


clear; close all; clc

load('MED_SM_LPRM_NDVI_MEM_VTCI_GRID_const40\ROW_59_COL_154.mat')

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(20130101 == date_list_selected(:,1));
endDate_pro_idx = find(20151231 == date_list_selected(:,1));



for i = 1:size(DataSet,1)  
    
    stn_name = DataSet{i, 1};
    
    allData = DataSet{i, 17};
    Date = allData(:,1);
    
    insitu_sm = allData(:,2);
    mean_insitu = nanmean(insitu_sm);
    std_insitu = nanstd(insitu_sm);
%     insitu_sm = smoothn(insitu_sm,10^-6);
    
    coarse_sm = allData(:,3);
    mean_coarse = nanmean(coarse_sm);
    std_coarse = nanstd(coarse_sm);    
%     coarse_sm = (coarse_sm - mean_coarse).*std_insitu/std_coarse + mean_insitu;
%     coarse_sm = smoothn(coarse_sm,10^-6);
    corr_coarse = round(DataSet{i, 15},2);
%     idx=find(~isnan(coarse_sm));
%     coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
    
    fine_sm = allData(:,4);    
    mean_fine = nanmean(fine_sm);
    std_fine = nanstd(fine_sm);
%     fine_sm = (fine_sm - mean_fine).*std_insitu/std_fine + mean_insitu;
%     fine_sm = smoothn(fine_sm,10^-6);
    corr_fine = round(DataSet{i, 16},2);
%     idx=find(~isnan(fine_sm));
%     fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');

    x = coarse_sm;
    y = fine_sm;
    c = ones(size(fine_sm));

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
    set(gca,'Xtick',0:0.1:1.0);
    set(gca,'Ytick',0:0.1:1.0);    
    grid on
    
    axis square
    
    xlabel (['Coarse SM (','m^3','/','m^3',')']);
    ylabel (['Fine SM (','m^3','/','m^3',')']);    
    
    hleg = legend([h1,h2],...
        '1:1 line',...
        ['Linear regression (slope = ',num2str(Slope),')'],...
        'Location','northwest');
    
    set(findall(gcf,'-property','FontSize'),'FontSize',15)
    
    
    saveas(gcf,['Results_figures/',stn_name,'_scatter'],'fig');
    saveas(gcf,['Results_figures/',stn_name,'_scatter'],'tif');
    
end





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