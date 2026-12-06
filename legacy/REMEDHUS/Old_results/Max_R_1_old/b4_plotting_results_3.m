% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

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
p_dist = [];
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
    [corrObs,pObs] = corrcoef(ts1, ts2,'rows','pairwise');    
    pObs = pObs(2,1);
    if pObs < 0.05
        corrObs = corrObs(2,1);
    else
        corrObs = NaN;
    end
    
    % Coarse SM (Col no 3)
    ts1 = Dataset_all{C(i,1), 24}(:,3); ts2 = Dataset_all{C(i,2), 24}(:,3);     
    [corrCoarse,pCoarse] = corrcoef(ts1, ts2,'rows','pairwise');    
    pCoarse = pCoarse(2,1);
    if pCoarse < 0.05
        corrCoarse = corrCoarse(2,1);
    else
        corrCoarse = NaN;
    end
    
    % Disaggregated SM (Col no 4)
    ts1 = Dataset_all{C(i,1), 24}(:,4); ts2 = Dataset_all{C(i,2), 24}(:,4);    
    [corrFine,pFine] = corrcoef(ts1, ts2,'rows','pairwise');    
    pFine = pFine(2,1);
    if pFine < 0.05
        corrFine = corrFine(2,1);
    else
        corrFine = NaN;
    end
    
    corr_dist = [corr_dist; distStations, corrObs,corrFine,corrCoarse];    
    p_dist = [p_dist; distStations, pObs,pFine,pCoarse];    
    
end

figure('units','normalized','outerposition',[0 0 1 1]);

p1 = scatter(corr_dist(:,1),corr_dist(:,2),'filles','d',... % In situ
    'MarkerEdgeColor',[215/255, 25/255, 28/255],...
    'MarkerFaceColor',[215/255, 25/255, 28/255]);

hold on

p2 = scatter(corr_dist(:,1),corr_dist(:,3),'filles','d',... % Fine
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);

p3 = scatter(corr_dist(:,1),corr_dist(:,4),'filles','d',... % Coaese
    'MarkerEdgeColor',[26/255, 150/255, 65/255],...
    'MarkerFaceColor',[26/255, 150/255, 65/255]);

hold off

hleg = legend([p1,p2,p3],...
    'In situ SM',...
    'Disaggregated SM (fine)',...    
    'CCI SM (coarse)',...        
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