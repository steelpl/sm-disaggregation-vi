% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

% %% Coarse vs fine SM density scatter plots
% 
% clear; close all; clc;
% 
% RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
% load(['Results_',RES,'.mat'])
% 
% sz = 20; % Marker size
% 
% % (1) R
% x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
% y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)
% cond = ones(size(y)); % dummy c
% 
% % cond = []; % condition
% % for i = 1:size(Dataset_all,1)
% %     
% %     temp_variables1 = Dataset_all{i, 24}(:,5);
% %     temp_variables2 = Dataset_all{i, 24}(:,6);
% %     
% %     cv1 = nanstd(temp_variables1)/nanmean(temp_variables1); % LST
% %     cv2 = nanstd(temp_variables2)/nanmean(temp_variables2); % VI
% %     
% %     cond = [cond;Dataset_all{i, 35}];    
% % end
% % corrcoef(cond,y-x,'rows','pairwise')
% 
% figure; whitebg([1 1 1]);
% 
% plot([-1 1],[-1 1],'k-.','linewidth',1);
% hold on
% scatter(x,y,sz,cond,'filles','d',... 
%     'MarkerEdgeColor',[44/255, 123/255, 182/255],...
%     'MarkerFaceColor',[44/255, 123/255, 182/255]);
% mdl = fitlm(x,y);
% % Intercept = table2array(mdl.Coefficients(1,1));
% % Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% plot(xx,y_hat(ind),'r--','linewidth',1);
% 
% hold off
% 
% % map = cbrewer('div', 'RdYlBu',30);
% % map = cbrewer('seq', 'YlGnBu',30);
% % colormap(map)
% % caxis([0.15 0.45])
% % cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% % ylabel(cbar, 'CV of NDVI');
% 
% set(gca,'xlim',[0 0.81],'ylim',[0 0.81]);
% set(gca,'Xtick',0:0.2:0.8);
% set(gca,'Ytick',0:0.2:0.8);
% 
% % grid on
% axis square
% 
% xlabel ('R_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('R_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% fullPath = ['Results_figures/',RES,'_MET_R'];
% saveas(gcf,fullPath,'tif');
% 
% % (2) RMSE
% x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
% y = cell2mat(Dataset_all(:,12)); % rmse(in-situ, sm_fine)
% cond = ones(size(y)); % dummy c
% 
% figure; whitebg([1 1 1]);
% 
% plot([0 1],[0 1],'k-.','linewidth',1);
% hold on
% scatter(x,y,sz,cond,'filles','d',... 
%     'MarkerEdgeColor',[44/255, 123/255, 182/255],...
%     'MarkerFaceColor',[44/255, 123/255, 182/255]);
% 
% mdl = fitlm(x,y);
% % Intercept = table2array(mdl.Coefficients(1,1));
% % Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% plot(xx,y_hat(ind),'r--','linewidth',1);
% hold off
% 
% % map = cbrewer('div', 'RdYlBu',30);
% % map = cbrewer('seq', 'YlGnBu',30);
% % colormap(map)
% % caxis([0.15 0.45])
% % cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% % ylabel(cbar, 'CV of NDVI');
% 
% set(gca,'xlim',[0 0.21],'ylim',[0 0.21]);
% set(gca,'Xtick',0:0.05:0.2);
% set(gca,'Ytick',0:0.05:0.2);
% 
% % grid on
% axis square
% 
% xlabel ('RMSE_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('RMSE_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% fullPath = ['Results_figures/',RES,'_MET_RMSE'];
% saveas(gcf,fullPath,'tif');
% 
% % (3) BIAS
% x = cell2mat(Dataset_all(:,13)); % bias(in-situ, sm_coarse)
% y = cell2mat(Dataset_all(:,14)); % bias(in-situ, sm_fine)
% % cond = ones(size(y)); % dummy c
% 
% figure; whitebg([1 1 1]);
% 
% plot([-1 1],[-1 1],'k-.','linewidth',1);
% hold on
% scatter(x,y,sz,cond,'filles','d',... 
%     'MarkerEdgeColor',[44/255, 123/255, 182/255],...
%     'MarkerFaceColor',[44/255, 123/255, 182/255]);
% 
% mdl = fitlm(x,y);
% % Intercept = table2array(mdl.Coefficients(1,1));
% % Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% plot(xx,y_hat(ind),'r--','linewidth',1);
% hold off
% 
% % map = cbrewer('div', 'RdYlBu',30);
% % map = cbrewer('seq', 'YlGnBu',30);
% % colormap(map)
% % caxis([0.15 0.45])
% % cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% % ylabel(cbar, 'CV of NDVI');
% 
% set(gca,'xlim',[-0.21 0.1],'ylim',[-0.21 0.1]);
% set(gca,'Xtick',-0.2:0.05:0.1);
% set(gca,'Ytick',-0.2:0.05:0.1);
% 
% % grid on
% axis square
% 
% xlabel ('Bias_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('Bias_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% fullPath = ['Results_figures/',RES,'_MET_Bias'];
% saveas(gcf,fullPath,'tif');
% 
% %(4) ubRMSE
% x = cell2mat(Dataset_all(:,15));  % bias(in-situ, sm_coarse)
% y = cell2mat(Dataset_all(:,16)); % bias(in-situ, sm_fine)
% % c = ones(size(y)); % dummy c
% 
% figure; whitebg([1 1 1]);
% 
% plot([-1 1],[-1 1],'k-.','linewidth',1);
% hold on
% scatter(x,y,sz,cond,'filles','d',... 
%     'MarkerEdgeColor',[44/255, 123/255, 182/255],...
%     'MarkerFaceColor',[44/255, 123/255, 182/255]);
% mdl = fitlm(x,y);
% 
% % Intercept = table2array(mdl.Coefficients(1,1));
% % Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% h2 = plot(xx,y_hat(ind),'r--','linewidth',1);
% hold off
% 
% % map = cbrewer('div', 'RdYlBu',30);
% % map = cbrewer('seq', 'YlGnBu',30);
% % colormap(map)
% % caxis([0 0.14])
% % cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% % ylabel(cbar, 'CV of NDVI');
% 
% set(gca,'xlim',[0 0.11],'ylim',[0 0.11]);
% set(gca,'Xtick',0:0.02:0.10);
% set(gca,'Ytick',0:0.02:0.10);
% 
% % grid on
% axis square
% 
% xlabel ('ubRMSE_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('ubRMSE_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
% 
% set(findall(gcf,'-property','FontSize'),'FontSize',15)
% 
% fullPath = ['Results_figures/',RES,'_MET_ubRMSE'];
% saveas(gcf,fullPath,'tif');


%% Coarse vs fine SM (1:1 plots) - optimized parameters Climate zone

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
load(['Results_',RES,'.mat'])

% (1) To load KG classification
[CC, ~] = geotiffread('wcs_25.tiff');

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

load(['Results_',RES,'.mat'])

CC_all = [];
for i = 1:size(Dataset_all,1)
    
    lat_stn = Dataset_all{i, 4};
    ROW = ceil((b - lat_stn)/0.25);
    
    lon_stn = Dataset_all{i, 5};
    COL = ceil((lon_stn - c)/0.25);
    
    temp_CC = CC_crop(ROW,COL);
    
    CC_all = [CC_all;temp_CC];
    
end

CC_all = single(CC_all);

CC_kind = unique(CC_all(:));


sz = 15; % Marker size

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

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on

R_all = [];
for i = 1:size(CC_kind,1)
    
    temp_CC = CC_kind(i,1);
    
    temp_x = x(temp_CC == CC_all);
    temp_y = y(temp_CC == CC_all);
    
    R_all = [R_all;temp_CC,nanmean(temp_x),nanstd(temp_x);...
        temp_CC,nanmean(temp_y),nanstd(temp_y)];
    
    temp_cond = cond(temp_CC == CC_all);
    
    if temp_CC == 2 % Arid
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[255/255, 0/255, 255/255],...
            'MarkerFaceColor',[255/255, 0/255, 255/255]);
        
        R_arid_coarse = temp_x;
        R_arid_fine = temp_y;
        
    elseif temp_CC == 3 % Temperate
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 0/255],...
            'MarkerFaceColor',[0/255, 255/255, 0/255]);
        
        R_temp_coarse = temp_x;
        R_temp_fine = temp_y;
        
    elseif temp_CC == 4 % Cold
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 255/255],...
            'MarkerFaceColor',[0/255, 255/255, 255/255]);
        
        R_cold_coarse = temp_x;
        R_cold_fine = temp_y;
        
    end
    
end

% mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% plot(xx,y_hat(ind),'r--','linewidth',1);

hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.81],'ylim',[0 0.81]);
set(gca,'Xtick',0:0.2:0.8);
set(gca,'Ytick',0:0.2:0.8);

% grid on
axis square

xlabel ('R_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('R_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_R'];
saveas(gcf,fullPath,'tif');

size_max = max([size(R_arid_coarse,1), size(R_temp_coarse,1),size(R_cold_coarse,1)]);
R_coarse = NaN*ones(size_max,3);
R_coarse(1:size(R_arid_coarse,1),1) = R_arid_coarse;
R_coarse(1:size(R_temp_coarse,1),2) = R_temp_coarse;
R_coarse(1:size(R_cold_coarse,1),3) = R_cold_coarse;

clear R_arid_coarse R_temp_coarse R_cold_coarse

R_fine = NaN*ones(size_max,3);
R_fine(1:size(R_arid_fine,1),1) = R_arid_fine;
R_fine(1:size(R_temp_fine,1),2) = R_temp_fine;
R_fine(1:size(R_cold_fine,1),3) = R_cold_fine;

clear R_arid_fine R_temp_fine R_cold_fine

% (2) RMSE
x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,12)); % rmse(in-situ, sm_fine)
cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on

RMSE_all = [];
for i = 1:size(CC_kind,1)
    
    temp_CC = CC_kind(i,1);
    
    temp_x = x(temp_CC == CC_all);
    temp_y = y(temp_CC == CC_all);
    
    RMSE_all = [RMSE_all;temp_CC,nanmean(temp_x),nanstd(temp_x);...
        temp_CC,nanmean(temp_y),nanstd(temp_y)];
    
    temp_cond = cond(temp_CC == CC_all);
    
    if temp_CC == 2 % Arid
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[255/255, 0/255, 255/255],...
            'MarkerFaceColor',[255/255, 0/255, 255/255]);
        
        RMSE_arid_coarse = temp_x;
        RMSE_arid_fine = temp_y;
        
    elseif temp_CC == 3 % Temperate
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 0/255],...
            'MarkerFaceColor',[0/255, 255/255, 0/255]);
        
        RMSE_temp_coarse = temp_x;
        RMSE_temp_fine = temp_y;
        
    elseif temp_CC == 4 % Cold
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 255/255],...
            'MarkerFaceColor',[0/255, 255/255, 255/255]);
        
        RMSE_cold_coarse = temp_x;
        RMSE_cold_fine = temp_y;
        
    end
    
end

% mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% plot(xx,y_hat(ind),'r--','linewidth',1);

hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.21],'ylim',[0 0.21]);
set(gca,'Xtick',0:0.05:0.2);
set(gca,'Ytick',0:0.05:0.2);

% grid on
axis square

xlabel ('RMSE_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('RMSE_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_RMSE'];
saveas(gcf,fullPath,'tif');

size_max = max([size(RMSE_arid_coarse,1), size(RMSE_temp_coarse,1),size(RMSE_cold_coarse,1)]);
RMSE_coarse = NaN*ones(size_max,3);
RMSE_coarse(1:size(RMSE_arid_coarse,1),1) = RMSE_arid_coarse;
RMSE_coarse(1:size(RMSE_temp_coarse,1),2) = RMSE_temp_coarse;
RMSE_coarse(1:size(RMSE_cold_coarse,1),3) = RMSE_cold_coarse;

clear RMSE_arid_coarse RMSE_temp_coarse RMSE_cold_coarse

RMSE_fine = NaN*ones(size_max,3);
RMSE_fine(1:size(RMSE_arid_fine,1),1) = RMSE_arid_fine;
RMSE_fine(1:size(RMSE_temp_fine,1),2) = RMSE_temp_fine;
RMSE_fine(1:size(RMSE_cold_fine,1),3) = RMSE_cold_fine;

clear RMSE_arid_fine RMSE_temp_fine RMSE_cold_fine

% (3) BIAS
x = cell2mat(Dataset_all(:,13)); % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,14)); % bias(in-situ, sm_fine)
% cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on

Bias_all = [];
for i = 1:size(CC_kind,1)
    
    temp_CC = CC_kind(i,1);
    
    temp_x = x(temp_CC == CC_all);
    temp_y = y(temp_CC == CC_all);
    
    Bias_all = [Bias_all;temp_CC,nanmean(temp_x),nanstd(temp_x);...
        temp_CC,nanmean(temp_y),nanstd(temp_y)];
    
    temp_cond = cond(temp_CC == CC_all);
    
    if temp_CC == 2 % Arid
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[255/255, 0/255, 255/255],...
            'MarkerFaceColor',[255/255, 0/255, 255/255]);
        
        BIAS_arid_coarse = temp_x;
        BIAS_arid_fine = temp_y;
        
    elseif temp_CC == 3 % Temperate
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 0/255],...
            'MarkerFaceColor',[0/255, 255/255, 0/255]);
        
        BIAS_temp_coarse = temp_x;
        BIAS_temp_fine = temp_y;
        
    elseif temp_CC == 4 % Cold
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 255/255],...
            'MarkerFaceColor',[0/255, 255/255, 255/255]);
        
        BIAS_cold_coarse = temp_x;
        BIAS_cold_fine = temp_y;
        
    end
    
end

% mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% plot(xx,y_hat(ind),'r--','linewidth',1);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[-0.21 0.1],'ylim',[-0.21 0.1]);
set(gca,'Xtick',-0.2:0.05:0.1);
set(gca,'Ytick',-0.2:0.05:0.1);

% grid on
axis square

xlabel ('Bias_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('Bias_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_Bias'];
saveas(gcf,fullPath,'tif');

size_max = max([size(BIAS_arid_coarse,1), size(BIAS_temp_coarse,1),size(BIAS_cold_coarse,1)]);
BIAS_coarse = NaN*ones(size_max,3);
BIAS_coarse(1:size(BIAS_arid_coarse,1),1) = BIAS_arid_coarse;
BIAS_coarse(1:size(BIAS_temp_coarse,1),2) = BIAS_temp_coarse;
BIAS_coarse(1:size(BIAS_cold_coarse,1),3) = BIAS_cold_coarse;

clear BIAS_arid_coarse BIAS_temp_coarse BIAS_cold_coarse

BIAS_fine = NaN*ones(size_max,3);
BIAS_fine(1:size(BIAS_arid_fine,1),1) = BIAS_arid_fine;
BIAS_fine(1:size(BIAS_temp_fine,1),2) = BIAS_temp_fine;
BIAS_fine(1:size(BIAS_cold_fine,1),3) = BIAS_cold_fine;

clear BIAS_arid_fine BIAS_temp_fine BIAS_cold_fine

%(4) ubRMSE
x = cell2mat(Dataset_all(:,15));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,16)); % bias(in-situ, sm_fine)
% c = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on

ubRMSE_all = [];
for i = 1:size(CC_kind,1)
    
    temp_CC = CC_kind(i,1);
    
    temp_x = x(temp_CC == CC_all);
    temp_y = y(temp_CC == CC_all);
    
    ubRMSE_all = [ubRMSE_all;temp_CC,nanmean(temp_x),nanstd(temp_x);...
        temp_CC,nanmean(temp_y),nanstd(temp_y)];
    
    temp_cond = cond(temp_CC == CC_all);
    
    if temp_CC == 2 % Arid
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[255/255, 0/255, 255/255],...
            'MarkerFaceColor',[255/255, 0/255, 255/255]);
        
        ubRMSE_arid_coarse = temp_x;
        ubRMSE_arid_fine = temp_y;
        
    elseif temp_CC == 3 % Temperate
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 0/255],...
            'MarkerFaceColor',[0/255, 255/255, 0/255]);
        
        ubRMSE_temp_coarse = temp_x;
        ubRMSE_temp_fine = temp_y;
        
    elseif temp_CC == 4 % Cold
        
        scatter(temp_x,temp_y,sz,temp_cond,'filles','d',...
            'MarkerEdgeColor',[0/255, 255/255, 255/255],...
            'MarkerFaceColor',[0/255, 255/255, 255/255]);
        
        ubRMSE_cold_coarse = temp_x;
        ubRMSE_cold_fine = temp_y;
        
    end
    
end

% mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
% y_hat = predict(mdl,x);
% [xx,ind] = sort(x);
% h2 = plot(xx,y_hat(ind),'r--','linewidth',1);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0 0.14])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.11],'ylim',[0 0.11]);
set(gca,'Xtick',0:0.02:0.10);
set(gca,'Ytick',0:0.02:0.10);

% grid on
axis square

xlabel ('ubRMSE_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('ubRMSE_{{\itin-situ} - Dis. SM (0.05^{\circ})}');

set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_ubRMSE'];
saveas(gcf,fullPath,'tif');

size_max = max([size(ubRMSE_arid_coarse,1), size(ubRMSE_temp_coarse,1),size(ubRMSE_cold_coarse,1)]);
ubRMSE_coarse = NaN*ones(size_max,3);
ubRMSE_coarse(1:size(ubRMSE_arid_coarse,1),1) = ubRMSE_arid_coarse;
ubRMSE_coarse(1:size(ubRMSE_temp_coarse,1),2) = ubRMSE_temp_coarse;
ubRMSE_coarse(1:size(ubRMSE_cold_coarse,1),3) = ubRMSE_cold_coarse;

clear ubRMSE_arid_coarse ubRMSE_temp_coarse ubRMSE_cold_coarse

ubRMSE_fine = NaN*ones(size_max,3);
ubRMSE_fine(1:size(ubRMSE_arid_fine,1),1) = ubRMSE_arid_fine;
ubRMSE_fine(1:size(ubRMSE_temp_fine,1),2) = ubRMSE_temp_fine;
ubRMSE_fine(1:size(ubRMSE_cold_fine,1),3) = ubRMSE_cold_fine;

clear ubRMSE_arid_fine ubRMSE_temp_fine ubRMSE_cold_fine

%% plotting boxplots

close all

metrics_all = [R_all,Bias_all(:,2:end),RMSE_all(:,2:end),ubRMSE_all(:,2:end)];

figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

position_C = 1:1:3;
position_F = 1.3:1:3.3;

% R
subplot(2,2,1);
box_C = boxplot(R_coarse,'colors',[215/255, 25/255, 28/255],'positions',position_C,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hc = findobj(gca,'Tag','Box'); hc = hc(1);
% set(findobj(gcf,'LineStyle','--'),'LineStyle','-')

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[215/255, 25/255, 28/255],'FaceAlpha',.1);
end

hold on

box_F = boxplot(R_fine,'colors',[44/255, 123/255, 182/255],'positions',position_F,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hf = findobj(gca,'Tag','Box'); hf = hf(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[44/255, 123/255, 182/255],'FaceAlpha',.1);
end

hold off   % Insert texts and labels

hleg = legend([hc, hf], 'CCI SM', 'Dis. SM');
set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northoutside','Orientation','horizontal',...
    'fontSize',10);

ylabel('R')

text('Position',[0.8,-0.2],'String','Arid')
text('Position',[1.8,-0.2],'String','Tem.')
text('Position',[2.8,-0.2],'String','Cold')

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[-0.1, 1]); % optimal Ns
set(gca,'Ytick',0:0.2:1);
set(gca,'xlim',[0.5, 3.8]); % optimal Ns
axis square
grid on

% Bias
subplot(2,2,2);
box_C = boxplot(BIAS_coarse,'colors',[215/255, 25/255, 28/255],'positions',position_C,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hc = findobj(gca,'Tag','Box'); hc = hc(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[215/255, 25/255, 28/255],'FaceAlpha',.1);
end

hold on

box_F = boxplot(BIAS_fine,'colors',[44/255, 123/255, 182/255],'positions',position_F,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hf = findobj(gca,'Tag','Box'); hf = hf(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[44/255, 123/255, 182/255],'FaceAlpha',.1);
end

hold off   % Insert texts and labels

% hleg = legend([hc, hf], 'CCI SM', 'Dis. SM');
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Location','northoutside','Orientation','horizontal',...
%     'fontSize',10);

ylabel(['Bias (','m^3','/','m^3',')'])

text('Position',[0.8,-0.23],'String','Arid')
text('Position',[1.8,-0.23],'String','Tem.')
text('Position',[2.8,-0.23],'String','Cold')

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[-0.2, 0.21]); % optimal Ns
set(gca,'Ytick',-0.2:0.1:0.2);
set(gca,'xlim',[0.5, 3.8]); % optimal Ns
axis square
grid on

% RMSE
subplot(2,2,3);
box_C = boxplot(RMSE_coarse,'colors',[215/255, 25/255, 28/255],'positions',position_C,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hc = findobj(gca,'Tag','Box'); hc = hc(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[215/255, 25/255, 28/255],'FaceAlpha',.1);
end

hold on

box_F = boxplot(RMSE_fine,'colors',[44/255, 123/255, 182/255],'positions',position_F,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hf = findobj(gca,'Tag','Box'); hf = hf(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[44/255, 123/255, 182/255],'FaceAlpha',.1);
end

hold off   % Insert texts and labels

% hleg = legend([hc, hf], 'CCI SM', 'Dis. SM');
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Location','northoutside','Orientation','horizontal',...
%     'fontSize',10);

ylabel(['RMSE (','m^3','/','m^3',')'])

text('Position',[0.8,0.03],'String','Arid')
text('Position',[1.8,0.03],'String','Tem.')
text('Position',[2.8,0.03],'String','Cold')

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[0.04, 0.20]); % optimal Ns
set(gca,'Ytick',0.04:0.04:0.20);
set(gca,'xlim',[0.5, 3.8]); % optimal Ns
axis square
grid on

% ubRMSE
subplot(2,2,4);
box_C = boxplot(ubRMSE_coarse,'colors',[215/255, 25/255, 28/255],'positions',position_C,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hc = findobj(gca,'Tag','Box'); hc = hc(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[215/255, 25/255, 28/255],'FaceAlpha',.1);
end

hold on

box_F = boxplot(ubRMSE_fine,'colors',[44/255, 123/255, 182/255],'positions',position_F,'width',0.2);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hf = findobj(gca,'Tag','Box'); hf = hf(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[44/255, 123/255, 182/255],'FaceAlpha',.1);
end

hold off   % Insert texts and labels

% hleg = legend([hc, hf], 'CCI SM', 'Dis. SM');
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Location','northoutside','Orientation','horizontal',...
%     'fontSize',10);

ylabel(['ubRMSE (','m^3','/','m^3',')'])

text('Position',[0.8,0.01],'String','Arid')
text('Position',[1.8,0.01],'String','Tem.')
text('Position',[2.8,0.01],'String','Cold')

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[0.02, 0.12]); % optimal Ns
set(gca,'Ytick',0.02:0.02:0.12);
set(gca,'xlim',[0.5, 3.8]); % optimal Ns
axis square
grid on

set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_BOX'];
saveas(gcf,fullPath,'tif');



%% Coarse vs fine SM (1:1 plots) - optimized parameters

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
load(['Results_',RES,'.mat'])

sz = 20; % Marker size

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

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','d',... 
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);
mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
plot(xx,y_hat(ind),'r--','linewidth',1);

hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.81],'ylim',[0 0.81]);
set(gca,'Xtick',0:0.2:0.8);
set(gca,'Ytick',0:0.2:0.8);

% grid on
axis square

xlabel ('R_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('R_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_R'];
saveas(gcf,fullPath,'tif');

% (2) RMSE
x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,12)); % rmse(in-situ, sm_fine)
cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([0 1],[0 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','d',... 
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
plot(xx,y_hat(ind),'r--','linewidth',1);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.21],'ylim',[0 0.21]);
set(gca,'Xtick',0:0.05:0.2);
set(gca,'Ytick',0:0.05:0.2);

% grid on
axis square

xlabel ('RMSE_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('RMSE_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_RMSE'];
saveas(gcf,fullPath,'tif');

% (3) BIAS
x = cell2mat(Dataset_all(:,13)); % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,14)); % bias(in-situ, sm_fine)
% cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','d',... 
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
plot(xx,y_hat(ind),'r--','linewidth',1);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[-0.21 0.1],'ylim',[-0.21 0.1]);
set(gca,'Xtick',-0.2:0.05:0.1);
set(gca,'Ytick',-0.2:0.05:0.1);

% grid on
axis square

xlabel ('Bias_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('Bias_{{\itin-situ} - Dis. SM (0.05^{\circ})}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_Bias'];
saveas(gcf,fullPath,'tif');

%(4) ubRMSE
x = cell2mat(Dataset_all(:,15));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,16)); % bias(in-situ, sm_fine)
% c = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','d',... 
    'MarkerEdgeColor',[44/255, 123/255, 182/255],...
    'MarkerFaceColor',[44/255, 123/255, 182/255]);
mdl = fitlm(x,y);

% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'r--','linewidth',1);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0 0.14])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.11],'ylim',[0 0.11]);
set(gca,'Xtick',0:0.02:0.10);
set(gca,'Ytick',0:0.02:0.10);

% grid on
axis square

xlabel ('ubRMSE_{{\itin-situ} - CCI SM (0.25^{\circ})}'); ylabel ('ubRMSE_{{\itin-situ} - Dis. SM (0.05^{\circ})}');

set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_ubRMSE'];
saveas(gcf,fullPath,'tif');

%% Coarse vs fine SM (1:1 plots) - optimized parameters

load(['Results_',RES,'_CONST.mat'])

sz = 20; % Marker size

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

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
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

xlabel ('R_{in-situ - CCI SM}'); ylabel ('R_{in-situ - Disaggregated SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_R_CONST'];
saveas(gcf,fullPath,'tif');

% (2) RMSE
x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,12)); % rmse(in-situ, sm_fine)
cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([0 1],[0 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
plot(xx,y_hat(ind),'b--','linewidth',1);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0.15 0.45])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.3],'ylim',[0 0.3]);
set(gca,'Xtick',0:0.05:0.3);
set(gca,'Ytick',0:0.05:0.3);

grid on
axis square

xlabel ('RMSE_{in-situ - CCI SM}'); ylabel ('RMSE_{in-situ - Disaggregated SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_RMSE_CONST'];
saveas(gcf,fullPath,'tif');

% (3) BIAS
x = cell2mat(Dataset_all(:,13));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,14)); % bias(in-situ, sm_fine)
% cond = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
plot(xx,y_hat(ind),'b--','linewidth',1);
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

xlabel ('Bias_{in-situ - CCI SM}'); ylabel ('Bias_{in-situ - Disaggregated SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_Bias_CONST'];
saveas(gcf,fullPath,'tif');

%(4) ubRMSE
x = cell2mat(Dataset_all(:,15));  % bias(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,16)); % bias(in-situ, sm_fine)
% c = ones(size(y)); % dummy c

figure; whitebg([1 1 1]);

plot([-1 1],[-1 1],'k-.','linewidth',1);
hold on
scatter(x,y,sz,cond,'filles','o')

mdl = fitlm(x,y);
% Intercept = table2array(mdl.Coefficients(1,1));
% Slope = round(table2array(mdl.Coefficients(2,1)),2);
y_hat = predict(mdl,x);
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
hold off

% map = cbrewer('div', 'RdYlBu',30);
% map = cbrewer('seq', 'YlGnBu',30);
% colormap(map)
% caxis([0 0.14])
% cbar = colorbar;%('Ticks',[0:0.1:0.8]);
% ylabel(cbar, 'CV of NDVI');

set(gca,'xlim',[0 0.15],'ylim',[0 0.15]);
set(gca,'Xtick',0:0.05:0.15);
set(gca,'Ytick',0:0.05:0.15);

grid on
axis square

xlabel ('ubRMSE_{in-situ - CCI SM}'); ylabel ('ubRMSE_{in-situ - Disaggregated SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_MET_ubRMSE_CONST'];
saveas(gcf,fullPath,'tif');

%% Boxplot of Metrics_1

load(['Results_',RES,'.mat'])

R_coarse = cell2mat(Dataset_all(:,9)); R_fine = cell2mat(Dataset_all(:,10)); 
RMSE_coarse = cell2mat(Dataset_all(:,11)); RMSE_fine = cell2mat(Dataset_all(:,12)); 
Bias_coarse = cell2mat(Dataset_all(:,13)); Bias_fine = cell2mat(Dataset_all(:,14)); 
ubRMSE_coarse = cell2mat(Dataset_all(:,15)); ubRMSE_fine = cell2mat(Dataset_all(:,16)); 

load(['Results_',RES,'_CONST.mat'])
R_fine_const = cell2mat(Dataset_all(:,10)); 
RMSE_fine_const = cell2mat(Dataset_all(:,12)); 
Bias_fine_const = cell2mat(Dataset_all(:,14)); 
ubRMSE_fine_const = cell2mat(Dataset_all(:,16)); 

figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

% R
subplot(1,4,1)
boxplot(R_coarse,'colors','r','positions',1,'width',0.2,'BoxStyle','filled','MedianStyle','target');
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
h1 = findobj(gca,'Tag','Box'); h1 = h1(1);
hold on  

boxplot(R_fine,'colors','b','positions',2,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
h2 = findobj(gca,'Tag','Box'); h2 = h2(1);

boxplot(R_fine_const,'colors','k','positions',3,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
h3 = findobj(gca,'Tag','Box'); h3 = h3(1);

hold off

delete(findobj(gca,'tag','Outliers'));

hleg = legend([h1, h2, h3], 'CCI SM', 'Dis. SM (opt)', 'Dis. SM (const)');    
set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northoutside','Orientation','horizontal',...
    'fontSize',10);

ylabel('R') 
set(gca,'ylim',[-0.21, 1]); 
set(gca,'Ytick',-0.2:0.2:1);
set(gca,'xlim',[0, 4]); 

axis square

% Bias
subplot(1,4,2)
boxplot(Bias_coarse,'colors','r','positions',1,'width',0.2,'BoxStyle','filled','MedianStyle','target'); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold on  

boxplot(Bias_fine,'colors','b','positions',2,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

boxplot(Bias_fine_const,'colors','k','positions',3,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

hold off

delete(findobj(gca,'tag','Outliers'));

ylabel(['Bias (','m^3','/','m^3',')'])
set(gca,'ylim',[-0.21, 0.2]); 
set(gca,'Ytick',-0.2:0.1:0.2);
set(gca,'xlim',[0, 4]); 
axis square

% RMSE
subplot(1,4,3)
boxplot(RMSE_coarse,'colors','r','positions',1,'width',0.2,'BoxStyle','filled','MedianStyle','target'); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold on  

boxplot(RMSE_fine,'colors','b','positions',2,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

boxplot(RMSE_fine_const,'colors','k','positions',3,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

hold off

delete(findobj(gca,'tag','Outliers'));

ylabel(['RMSE (','m^3','/','m^3',')'])
set(gca,'ylim',[0, 0.2]); 
set(gca,'Ytick',0:0.05:0.2);
set(gca,'xlim',[0, 4]); 
axis square

% ubRMSE
subplot(1,4,4)
boxplot(ubRMSE_coarse,'colors','r','positions',1,'width',0.2,'BoxStyle','filled','MedianStyle','target'); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold on  

boxplot(ubRMSE_fine,'colors','b','positions',2,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

boxplot(ubRMSE_fine_const,'colors','k','positions',3,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

hold off   

delete(findobj(gca,'tag','Outliers'));

ylabel(['ubRMSE (','m^3','/','m^3',')'])
set(gca,'ylim',[0, 0.13]); 
set(gca,'Ytick',0:0.02:0.12);
set(gca,'xlim',[0, 4]); 
axis square

saveas(gcf,['Results_figures/',RES,'_MET_all_matrics_1'],'tif');

[hR,~] = ttest(R_coarse,R_fine); % R
[hB,~] = ttest(Bias_coarse,Bias_fine); % Bias
[hRM,~] = ttest(RMSE_coarse,RMSE_fine); %  RMSE
[hubRM,~] = ttest(ubRMSE_coarse,ubRMSE_fine); %ubRMSE

disp(num2str([hR, hB, hRM, hubRM]))

%% Boxplot of Metrics_2

size_max = max([size(R_coarse,1), size(R_fine,1),size(R_fine_const,1)]);

R_all = NaN(size_max,3);
R_all(1:size(R_coarse,1),1) = R_coarse;
R_all(1:size(R_fine,1),2) = R_fine;
R_all(1:size(R_fine_const,1),3) = R_fine_const;

RMSE_all = NaN(size_max,3);
RMSE_all(1:size(R_coarse,1),1) = RMSE_coarse;
RMSE_all(1:size(R_fine,1),2) = RMSE_fine;
RMSE_all(1:size(R_fine_const,1),3) = RMSE_fine_const;

Bias_all = NaN(size_max,3);
Bias_all(1:size(R_coarse,1),1) = Bias_coarse;
Bias_all(1:size(R_fine,1),2) = Bias_fine;
Bias_all(1:size(R_fine_const,1),3) = Bias_fine_const;

ubRMSE_all = NaN(size_max,3);
ubRMSE_all(1:size(R_coarse,1),1) = ubRMSE_coarse;
ubRMSE_all(1:size(R_fine,1),2) = ubRMSE_fine;
ubRMSE_all(1:size(R_fine_const,1),3) = ubRMSE_fine_const;

figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

% R
subplot(1,4,1)
boxplot(R_all);
set(gca,'XTickLabel',{'CCI SM', 'Opt', 'Const'})  

delete(findobj(gca,'tag','Outliers'));

ylabel('R') 
set(gca,'ylim',[-0.21, 1]); 
set(gca,'Ytick',-0.2:0.2:1);
axis square

% Bias
subplot(1,4,2)
boxplot(Bias_all); 
set(gca,'XTickLabel',{'CCI SM', 'Opt', 'Const'})  

delete(findobj(gca,'tag','Outliers'));

ylabel(['Bias (','m^3','/','m^3',')'])
set(gca,'ylim',[-0.21, 0.2]); 
set(gca,'Ytick',-0.2:0.1:0.2);
axis square

% RMSE
subplot(1,4,3)
boxplot(RMSE_all); 
set(gca,'XTickLabel',{'CCI SM', 'Opt', 'Const'})  

delete(findobj(gca,'tag','Outliers'));

ylabel(['RMSE (','m^3','/','m^3',')'])
set(gca,'ylim',[0, 0.2]); 
set(gca,'Ytick',0:0.05:0.2);
axis square

% ubRMSE
subplot(1,4,4)
boxplot(ubRMSE_all); 
set(gca,'XTickLabel',{'CCI SM', 'Opt', 'Const'})  

delete(findobj(gca,'tag','Outliers'));

ylabel(['ubRMSE (','m^3','/','m^3',')'])
set(gca,'ylim',[0, 0.13]); 
set(gca,'Ytick',0:0.02:0.12);
axis square

saveas(gcf,['Results_figures/',RES,'_MET_all_matrics_2'],'tif');

%% Boxplot of Parameters

load(['Results_',RES,'.mat'])

opt_decay = cell2mat(Dataset_all(:,19)); 
opt_k = cell2mat(Dataset_all(:,20)); 
maxFit = cell2mat(Dataset_all(:,21)); 
opt_L = cell2mat(Dataset_all(:,22)); 

figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

% Alpha
subplot(1,4,1)
boxplot(opt_decay);
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
h1 = findobj(gca,'Tag','Box'); h1 = h1(1);

delete(findobj(gca,'tag','Outliers'));
ylabel('\alpha') 
% set(gca,'ylim',[0.79, 1.01]); 
% set(gca,'Ytick',0.8:0.05:1);
axis square

% Optimal window size
subplot(1,4,2)
boxplot(opt_k); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

delete(findobj(gca,'tag','Outliers'));
ylabel('Window size (k, days)') 
axis square

% Maximum R squared
subplot(1,4,3)
boxplot(maxFit); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

delete(findobj(gca,'tag','Outliers'));
ylabel('Maximum R^{2}')
axis square

% Optimal L
subplot(1,4,4)
boxplot(opt_L); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

delete(findobj(gca,'tag','Outliers'));
ylabel('Linear coeff. (L)')
set(gca,'ylim',[-0.03, 0.33]); 
set(gca,'Ytick',0:0.1:0.30);
axis square

saveas(gcf,['Results_figures/',RES,'_MET_all_parameters'],'tif');


%% Parameters statistics with climate zones

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

% (1) To load KG classification
[CC, GR] = geotiffread('wcs_25.tiff');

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

load(['Results_',RES,'.mat'])

CC_all = [];
for i = 1:size(Dataset_all,1)
    
    lat_stn = Dataset_all{i, 4};
    ROW = ceil((b - lat_stn)/0.25);
    
    lon_stn = Dataset_all{i, 5};
    COL = ceil((lon_stn - c)/0.25);
    
    temp_CC = CC_crop(ROW,COL);
    
    CC_all = [CC_all;temp_CC];
    
end

CC_all = single(CC_all);

CC_kind = unique(CC_all(:));

opt_decay = cell2mat(Dataset_all(:,19)); 
opt_k = cell2mat(Dataset_all(:,20)); 
maxFit = cell2mat(Dataset_all(:,21)); 
opt_L = cell2mat(Dataset_all(:,22)); 
CV_VI = cell2mat(Dataset_all(:,37)); 
CV_SM = cell2mat(Dataset_all(:,38)); 
CV_SMVI = CV_SM./CV_VI;

Statistics_all = [];
Corr_all = [];
for i = 1:size(CC_kind,1)
    
    temp_CC = CC_kind(i,1);
    
    tempIdx = find(temp_CC == CC_all&maxFit>-9999);
    no_stn = size(tempIdx,1);
    
    tempSta_alpha = [temp_CC,no_stn,nanmean(opt_decay(tempIdx,1)), nanstd(opt_decay(tempIdx,1)),...
        prctile(opt_decay(tempIdx,1),50), prctile(opt_decay(tempIdx,1),25), prctile(opt_decay(tempIdx,1),75)];
            
    tempSta_k = [temp_CC,no_stn,nanmean(opt_k(tempIdx,1)), nanstd(opt_k(tempIdx,1)),...
        prctile(opt_k(tempIdx,1),50), prctile(opt_k(tempIdx,1),25), prctile(opt_k(tempIdx,1),75)];
    
    [R_k_VI,~] = corrcoef(opt_k(tempIdx,1),CV_VI(tempIdx,1)); R_k_VI = R_k_VI(2,1);
    [R_k_SM,~] = corrcoef(opt_k(tempIdx,1),CV_SM(tempIdx,1)); R_k_SM = R_k_SM(2,1);
    [R_k_SMVI,~] = corrcoef(opt_k(tempIdx,1),CV_SMVI(tempIdx,1)); R_k_SMVI = R_k_SMVI(2,1);
    
    tempSta_L = [temp_CC,no_stn,nanmean(opt_L(tempIdx,1)), nanstd(opt_L(tempIdx,1)),...
        prctile(opt_L(tempIdx,1),50), prctile(opt_L(tempIdx,1),25), prctile(opt_L(tempIdx,1),75)];
    
    [R_L_VI,~] = corrcoef(opt_L(tempIdx,1),CV_VI(tempIdx,1)); R_L_VI = R_L_VI(2,1);
    [R_L_SM,~] = corrcoef(opt_L(tempIdx,1),CV_SM(tempIdx,1)); R_L_SM = R_L_SM(2,1);
    [R_L_SMVI,~] = corrcoef(opt_L(tempIdx,1),CV_SMVI(tempIdx,1)); R_L_SMVI = R_L_SMVI(2,1);
    
    tempSta_maxFit = [temp_CC,no_stn,nanmean(maxFit(tempIdx,1)), nanstd(maxFit(tempIdx,1)),...
        prctile(maxFit(tempIdx,1),50), prctile(maxFit(tempIdx,1),25), prctile(maxFit(tempIdx,1),75)];       
    
    tempSta_CvVI = [temp_CC,no_stn,nanmean(CV_VI(tempIdx,1)), nanstd(CV_VI(tempIdx,1)),...
        prctile(CV_VI(tempIdx,1),50), prctile(CV_VI(tempIdx,1),25), prctile(CV_VI(tempIdx,1),75)];
    
     tempSta_CvSM = [temp_CC,no_stn,nanmean(CV_SM(tempIdx,1)), nanstd(CV_SM(tempIdx,1)),...
        prctile(CV_SM(tempIdx,1),50), prctile(CV_SM(tempIdx,1),25), prctile(CV_SM(tempIdx,1),75)];
    
    tempSta_CvVISM = [temp_CC,no_stn,nanmean(CV_SMVI(tempIdx,1)), nanstd(CV_SMVI(tempIdx,1)),...
        prctile(CV_SMVI(tempIdx,1),50), prctile(CV_SMVI(tempIdx,1),25), prctile(CV_SMVI(tempIdx,1),75)];
    
    Statistics_all = [Statistics_all;tempSta_alpha;tempSta_k;tempSta_L;tempSta_maxFit;...
        tempSta_CvVI;tempSta_CvSM;tempSta_CvVISM];     
    
    Corr_all = [Corr_all;temp_CC,R_k_VI,R_L_VI,R_k_SM,R_L_SM,R_k_SMVI,R_L_SMVI];
    
end