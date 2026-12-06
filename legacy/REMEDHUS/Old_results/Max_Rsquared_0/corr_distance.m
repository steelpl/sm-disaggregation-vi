% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to generate corr-distance diagram

%% Diaggregated SM vs. In-situ SM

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

corr_dist_obs = [];
corr_dist_dis = [];
for i = 1:size(C,1)
    
    % For observations (in-situ SM)
    RowCol1 = [Dataset_all{C(i,1),21}, Dataset_all{C(i,1),22}];    
    RowCol2 = [Dataset_all{C(i,2),21}, Dataset_all{C(i,2),22}];
    
    pt1 = [b - ((RowCol1(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol1(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];    
    pt2 = [b - ((RowCol2(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol2(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];
%     pt1 = [Dataset_all{C(i,1),4}, Dataset_all{C(i,1),5}];    
%     pt2 = [Dataset_all{C(i,2),4}, Dataset_all{C(i,2),5}];
    
    [distObs,~] = distance(pt1,pt2);
    distObs = deg2km(distObs);
    
    ts1 = Dataset_all{C(i,1), 24}(:,2);
    ts2 = Dataset_all{C(i,2), 24}(:,2);
    
    [corrObs,~] = corrcoef(ts1, ts2,'rows','pairwise');
    corrObs = corrObs(2,1);
    
    corr_dist_obs = [corr_dist_obs; distObs, corrObs];
    
    
    % For disaggregated SM
    RowCol1 = [Dataset_all{C(i,1),21}, Dataset_all{C(i,1),22}];    
    RowCol2 = [Dataset_all{C(i,2),21}, Dataset_all{C(i,2),22}];
    
    pt1 = [b - ((RowCol1(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol1(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];    
    pt2 = [b - ((RowCol2(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol2(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];
    
    [distDis,~] = distance(pt1,pt2);
    distDis = deg2km(distDis);
    
    ts1 = Dataset_all{C(i,1), 24}(:,4); % Col no 4 is disaggregated SM
    ts2 = Dataset_all{C(i,2), 24}(:,4);
    
    [corrDis,~] = corrcoef(ts1, ts2,'rows','pairwise');
    corrDis = corrDis(2,1);
    
    corr_dist_dis = [corr_dist_dis; distDis, corrDis];
    
end

figure('units','normalized','outerposition',[0 0 1 1]);

p1 = scatter(corr_dist_obs(:,1),corr_dist_obs(:,2),'filles','d',...
    'MarkerEdgeColor',[215/255, 25/255, 28/255],...
    'MarkerFaceColor',[215/255, 25/255, 28/255]);

hold on

p2 = scatter(corr_dist_dis(:,1),corr_dist_dis(:,2),'filles','d',...
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);

hold off

hleg = legend([p1,p2],...
    'In situ SM',...
    'Disaggregated SM',...    
    'Location','southeast',...
    'Orientation','horizontal');

set(hleg,'Interpreter','none')

axis tight
xlabel('Distance (km)');
ylabel('Correlation Coefficients');

set(gca,'YLim',[-0.05 1.05],'YColor', 'k','YTick',0:0.1:1.0)
set(findall(gcf,'-property','FontSize'),'FontSize',14)

saveas(gcf,['Results_figures/',RES,'_corr-dist_fine'],'tif');

%% Coarse SM vs. In-situ SM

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

corr_dist_obs = [];
corr_dist_dis = [];
for i = 1:size(C,1)
    
    % For observations (in-situ SM)
    RowCol1 = [Dataset_all{C(i,1),21}, Dataset_all{C(i,1),22}];    
    RowCol2 = [Dataset_all{C(i,2),21}, Dataset_all{C(i,2),22}];
    
    pt1 = [b - ((RowCol1(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol1(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];    
    pt2 = [b - ((RowCol2(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol2(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];
%     pt1 = [Dataset_all{C(i,1),4}, Dataset_all{C(i,1),5}];    
%     pt2 = [Dataset_all{C(i,2),4}, Dataset_all{C(i,2),5}];
    
    [distObs,~] = distance(pt1,pt2);
    distObs = deg2km(distObs);
    
    ts1 = Dataset_all{C(i,1), 24}(:,2);
    ts2 = Dataset_all{C(i,2), 24}(:,2);
    
    [corrObs,~] = corrcoef(ts1, ts2,'rows','pairwise');
    corrObs = corrObs(2,1);
    
    corr_dist_obs = [corr_dist_obs; distObs, corrObs];
    
    
    % For disaggregated SM
    RowCol1 = [Dataset_all{C(i,1),21}, Dataset_all{C(i,1),22}];    
    RowCol2 = [Dataset_all{C(i,2),21}, Dataset_all{C(i,2),22}];
    
    pt1 = [b - ((RowCol1(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol1(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];    
    pt2 = [b - ((RowCol2(1,1)-1)*cellSizeTobe + cellSizeTobe/2),...
        c + ((RowCol2(1,2)-1)*cellSizeTobe + cellSizeTobe/2)];
    
    [distDis,~] = distance(pt1,pt2);
    distDis = deg2km(distDis);
    
    ts1 = Dataset_all{C(i,1), 24}(:,3); % Col no 3 is disaggregated SM
    ts2 = Dataset_all{C(i,2), 24}(:,3); 
    
    [corrDis,~] = corrcoef(ts1, ts2,'rows','pairwise');
    corrDis = corrDis(2,1);
    
    corr_dist_dis = [corr_dist_dis; distDis, corrDis];
    
end

figure('units','normalized','outerposition',[0 0 1 1]);

p1 = scatter(corr_dist_obs(:,1),corr_dist_obs(:,2),'filles','d',...
    'MarkerEdgeColor',[215/255, 25/255, 28/255],...
    'MarkerFaceColor',[215/255, 25/255, 28/255]);

hold on

p2 = scatter(corr_dist_dis(:,1),corr_dist_dis(:,2),'filles','d',...
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);

hold off

hleg = legend([p1,p2],...
    'In situ SM',...
    'Coarse SM',...    
    'Location','southeast',...
    'Orientation','horizontal');

set(hleg,'Interpreter','none')

axis tight
xlabel('Distance (km)');
ylabel('Correlation Coefficients');

set(gca,'YLim',[-0.05 1.05],'YColor', 'k','YTick',0:0.1:1.0)
set(findall(gcf,'-property','FontSize'),'FontSize',14)

saveas(gcf,['Results_figures/',RES,'_corr-dist_coarse'],'tif');