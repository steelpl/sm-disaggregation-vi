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