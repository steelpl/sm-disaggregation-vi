% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

%% Time series of station locations

clear;  close all; clc

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
CNT = [];%'_USA'; % '_CONST', '_USA', or []
load(['Results_REMEDHUS_',RES,CNT,'.mat'])

date_list = FUN_GenDateList(2009, 2020);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

sz = 10;
for i = 1:size(Dataset_all,1)
    
    stn_name = Dataset_all{i, 3};
    
    allData = Dataset_all{i, 34};
    
    Date = allData(:,1);
    insitu_sm = allData(:,2);
    coarse_sm = allData(:,3);
    fine_sm = allData(:,4);
    coarse_rain = allData(:,7);
    
    corr_coarse = round(Dataset_all{i, 9},2);
    corr_fine = round(Dataset_all{i, 10},2);
    
    % Partial data
    startDate = 20100101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);    
    
    startDate_pro_idx = find(20100101 == date_list_selected(:,1));
    endDate_pro_idx = find(20111231 == date_list_selected(:,1));
    
    Date_partial = Date(startDate_pro_idx:endDate_pro_idx,1);
    
    Date_linear = [];
    for i = 1:size(date_list_selected,1)
        Date_linear = [Date_linear;datenum(num2str(date_list_selected(i,1)),'yyyymmdd')];
        
    end
    
    Date_linear_partial = Date_linear(startDate_pro_idx:endDate_pro_idx,1);
    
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
    
    Dates = [20100101;20100701;20110101;20110701;20111231];
    xData = [];
    for i = 1:size(Dates,1)
        xData = [xData;datenum(num2str(Dates(i,1)),'yyyymmdd')];
        
    end
    %     xData = linspace(Date_partial(1,1), Date_partial(end,1),5);    
    
    axesPosition = [100 290 1050 200];  %# Axes position, in pixels
    axesPosition_preci = [100 510 1050 90];  %# Axes position, in pixels
    yWidth = 30;                      %# y axes spacing, in pixels
    xLimit = [xData(1,1) xData(end,1)];%# Range of x values
    xOffset = -yWidth*diff(xLimit)/axesPosition(3);
    
    % Soil moisture
    h1 = axes('Units','pixels','Position',axesPosition,...
        'YAxisLocation','left',...
        'Color','w','XColor','k','YColor','k',...
        'XLim',xLimit,'YLim',[-0.05 0.65],...
        'YTick',[0:0.2:0.6],...
        'XTick',[],'XTickLabel',[],'NextPlot','add');     
    
    xData = double(xData);
    set(h1,'XTick',xData);
    set(h1,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
    
    % Precipitation
    h2 = axes('Units','pixels','Position',axesPosition_preci,...
        'Color','w','XColor','k','YColor','k',...
        'XLim',xLimit,'YLim',[0 40],...
        'YTick',[0:15:30],...
        'XTick',[],'XTickLabel',[],'NextPlot','add',...
        'YDir','reverse');          
    
    ylabel(h1,['SM (','m^3','/','m^3',')']);
    ylabel(h2,'P (mm/day)');
    
    p0 =  plot(h1,Date_partial,insitu_sm_partial,'g-','Linewidth',1.5);
    %     idx = ~isnan(insitu_sm_partial);
    %     p0 =  plot(Date_partial(idx),insitu_sm_partial(idx),'b-','Linewidth',0.5);
    hold on
    
    p1 = scatter(h1,Date_partial,coarse_sm_partial,sz,ones(size(coarse_sm_partial)),'filles','o',...
        'MarkerEdgeColor',[215/255, 25/255, 28/255],...
        'MarkerFaceColor',[215/255, 25/255, 28/255]);
            
    p2 = scatter(h1,Date_partial,fine_sm_partial,sz,ones(size(fine_sm_partial)),'filles','d',...
        'MarkerEdgeColor',[44/255, 123/255, 182/255],...
        'MarkerFaceColor',[44/255, 123/255, 182/255]);
    
    p3 = bar(h2, Date_linear_partial,coarse_rain,...
        'EdgeColor','b','FaceColor','b'); % Precipitation    
    
    hold off   
    
    hleg1 = legend(p3,...
        'Rainfall',...        
        'Location','southeast',...
        'Orientation','horizontal');   
    
    set(hleg1,'Interpreter','tex')    

    
    hleg2 = legend([p0,p1,p2],...         
        'In situ SM',...
        ['CCI SM R= ',num2str(corr_coarse,'%.2f')],...%'Coarse SM',...
        ['Dis. SM R= ',num2str(corr_fine,'%.2f')],...%'Fine SM',...
        'Location','northeast',...
        'Orientation','horizontal');   
    
    set(hleg2,'Interpreter','tex')    
    
   
    set(findall(gcf,'-property','FontSize'),'FontSize',20)
    
    saveas(gcf,['Results_figures/',RES,'_TS',CNT,'_',stn_name],'tif');
    
    close all
    
end

%% Plotting R-distance diagrams

clear; close all; clc

sz = 25;
CNT = [];%'_USA';%'_USA'; % '_CONST', '_USA', or []

% MED scale
load(['Results_REMEDHUS_MED',CNT,'.mat'])
v = 1:size(Dataset_all,1); C = nchoosek(v,2);

corr_dist_MED = []; 
% p_dist = [];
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
    
    % In-situ SM (Col no 2)
    ts1 = Dataset_all{C(i,1), 34}(:,2); ts2 = Dataset_all{C(i,2), 34}(:,2);
    tempDS = [ts1, ts2];
    [any_nan_rows, ~] = find(isnan(tempDS));
    tempDS(any_nan_rows,:) = [];
    noData = size(tempDS,1);
    [corrObs,~] = corrcoef(ts1, ts2,'rows','pairwise');
    %     pObs = pObs(2,1);
    if noData >= 100
        corrObs = corrObs(2,1);
    else
        corrObs = NaN;
    end
    
    % Coarse SM (Col no 3)
    ts1 = Dataset_all{C(i,1), 34}(:,3); ts2 = Dataset_all{C(i,2), 34}(:,3);
    tempDS = [ts1, ts2];
    [any_nan_rows, ~] = find(isnan(tempDS));
    tempDS(any_nan_rows,:) = [];
    noData = size(tempDS,1);
    [corrCoarse,~] = corrcoef(ts1, ts2,'rows','pairwise');
    %     pObs = pObs(2,1);
    if noData >= 100
        corrCoarse = corrCoarse(2,1);
    else
        corrCoarse = NaN;
    end
    
    % Disaggregated SM (Col no 4)
    ts1 = Dataset_all{C(i,1), 34}(:,4); ts2 = Dataset_all{C(i,2), 34}(:,4);
    tempDS = [ts1, ts2];
    [any_nan_rows, ~] = find(isnan(tempDS));
    tempDS(any_nan_rows,:) = [];
    noData = size(tempDS,1);
    [corrFine,~] = corrcoef(ts1, ts2,'rows','pairwise');
    %     pObs = pObs(2,1);
    if noData >= 100
        corrFine = corrFine(2,1);
        
    else
        corrFine = NaN;
        
    end
    
    corr_dist_MED = [corr_dist_MED; distStations, corrObs,corrFine,corrCoarse];
    %     p_dist = [p_dist; distStations, pObs,pFine,pCoarse];
    
end

[any_nan_rows, ~] = find(isnan(corr_dist_MED));
corr_dist_MED(any_nan_rows,:) = [];

% FINE scale
load(['Results_REMEDHUS_FINE',CNT,'.mat'])

v = 1:size(Dataset_all,1); C = nchoosek(v,2);
corr_dist_FINE = []; 
% p_dist = [];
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
    
    % In-situ SM (Col no 2)
    ts1 = Dataset_all{C(i,1), 34}(:,2); ts2 = Dataset_all{C(i,2), 34}(:,2);
    tempDS = [ts1, ts2];
    [any_nan_rows, ~] = find(isnan(tempDS));
    tempDS(any_nan_rows,:) = [];
    noData = size(tempDS,1);
    [corrObs,~] = corrcoef(ts1, ts2,'rows','pairwise');
    %     pObs = pObs(2,1);
    if noData >= 100
        corrObs = corrObs(2,1);
    else
        corrObs = NaN;
    end
    
    % Coarse SM (Col no 3)
    ts1 = Dataset_all{C(i,1), 34}(:,3); ts2 = Dataset_all{C(i,2), 34}(:,3);
    tempDS = [ts1, ts2];
    [any_nan_rows, ~] = find(isnan(tempDS));
    tempDS(any_nan_rows,:) = [];
    noData = size(tempDS,1);
    [corrCoarse,~] = corrcoef(ts1, ts2,'rows','pairwise');
    %     pObs = pObs(2,1);
    if noData >= 100
        corrCoarse = corrCoarse(2,1);
    else
        corrCoarse = NaN;
    end
    
    % Disaggregated SM (Col no 4)
    ts1 = Dataset_all{C(i,1), 34}(:,4); ts2 = Dataset_all{C(i,2), 34}(:,4);
    tempDS = [ts1, ts2];
    [any_nan_rows, ~] = find(isnan(tempDS));
    tempDS(any_nan_rows,:) = [];
    noData = size(tempDS,1);
    [corrFine,~] = corrcoef(ts1, ts2,'rows','pairwise');
    %     pObs = pObs(2,1);
    if noData >= 100
        corrFine = corrFine(2,1);
        
    else
        corrFine = NaN;
        
    end
    
    corr_dist_FINE = [corr_dist_FINE; distStations, corrObs,corrFine,corrCoarse];
    %     p_dist = [p_dist; distStations, pObs,pFine,pCoarse];
    
end

[any_nan_rows, ~] = find(isnan(corr_dist_FINE));
corr_dist_FINE(any_nan_rows,:) = [];


figure('units','normalized','outerposition',[0 0 1 1]);
subplot(4,1,2:3);

p1 = scatter(corr_dist_MED(:,1),corr_dist_MED(:,2),sz,'filles','o',... % In situ
    'MarkerEdgeColor',[0/255,255/255,0/255],...
    'MarkerFaceColor',[0/255,255/255,0/255]);

hold on

p2 = scatter(corr_dist_MED(:,1),corr_dist_MED(:,4),sz,'filles','s',... % Coaese
    'MarkerEdgeColor',[215/255, 25/255, 28/255],...
    'MarkerFaceColor',[215/255, 25/255, 28/255]);

p3 = scatter(corr_dist_MED(:,1),corr_dist_MED(:,3),sz,'filles','d',... % 0.05
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);

% p4 = scatter(corr_dist_FINE(:,1),corr_dist_FINE(:,3),sz,'filles','p',... % 0.01
%     'MarkerEdgeColor',[152/255,78/255,163/255],...
%     'MarkerFaceColor',[152/255,78/255,163/255]);

hold off

hleg = legend([p1,p2,p3],...
    '{\itin-situ} SM',...
    'CCI SM (0.25^{\circ})',...        
    'Dis. SM (0.05^{\circ})',...           
    'Location','southoutside',...
    'Orientation','horizontal');

% hleg = legend([p1,p2,p3,p4],...
%     '{\itin-situ} SM',...
%     'CCI SM (0.25^{\circ})',...        
%     'Dis. SM (0.05^{\circ})',...       
%     'Dis. SM (0.01^{\circ})',...       
%     'Location','southeast',...
%     'Orientation','vertical');

set(hleg,'Interpreter','tex')

axis tight
xlabel('Distance (km)'); ylabel('R');
% title('REMEDHUS R - distance diagram','interpreter','none')

set(gca,'XLim',[4 36],'YColor', 'k','YTick',5:5:35)
set(gca,'YLim',[0.15 1.05],'YColor', 'k','YTick',0.2:0.2:1.0)
set(findall(gcf,'-property','FontSize'),'FontSize',20)

saveas(gcf,['Results_figures/','CD diagranm',CNT],'tif');

% Histogram
R_insitu = corr_dist_FINE(:,2);
R_coarse = corr_dist_FINE(:,4);
R_MED = corr_dist_MED(:,3); % 0.05
% R_Fine = corr_dist_FINE(:,3); % 0.01

size_max = max([size(R_insitu,1), size(R_coarse,1),size(R_MED,1)]);
% size_max = max([size(R_insitu,1), size(R_coarse,1),size(R_MED,1),size(R_Fine,1)]);
R_all = NaN(size_max,3);
R_all(1:size(R_insitu,1),1) = R_insitu;
R_all(1:size(R_coarse,1),2) = R_coarse;
R_all(1:size(R_MED,1),3) = R_MED;
% R_all(1:size(R_Fine,1),4) = R_Fine;


figure;
boxplot(R_all);
xtl = {'{\itin-situ} SM', 'CCI SM  (0.25^{\circ})','Dis. SM  (0.05^{\circ})'};
xtl = cellfun(@(x) strrep(x,'  ','\newline'), xtl,'UniformOutput',false);
h = my_xticklabels(gca,[1 2 3],xtl);

% xtl = {'{\itin-situ} SM', 'CCI SM  (0.25^{\circ})','Dis. SM  (0.05^{\circ})','Dis. SM  (0.01^{\circ})'};
% xtl = cellfun(@(x) strrep(x,'  ','\newline'), xtl,'UniformOutput',false);
% h = my_xticklabels(gca,[1 2 3 4],xtl);

delete(findobj(gca,'tag','Outliers'));

ylabel('R');
set(gca,'ylim',[0.15, 1.05]); 
set(gca,'Ytick',0.2:0.2:1);

set(findall(gcf,'-property','FontSize'),'FontSize',13)

axis square

% title('REMEDHUS R - distance diagram','interpreter','none')

saveas(gcf,['Results_figures/','CD histogram',CNT],'tif');