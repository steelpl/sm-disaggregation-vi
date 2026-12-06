% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

%% Coarse vs fine SM

clear; close all; clc;

RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'
load(['Results_REMEDHUS_',RES,'.mat'])

sz = 30; % Marker size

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

xlabel ('R_{in situ - Coarse SM}'); ylabel ('R_{in situ - Fine SM}');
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

xlabel ('RMSE_{in situ - Coarse SM}'); ylabel ('RMSE_{in situ - Fine SM}');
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

xlabel ('Bias_{in situ - Coarse SM}'); ylabel ('Bias_{in situ - Fine SM}');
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

xlabel ('ubRMSE_{in situ - Coarse SM}'); ylabel ('ubRMSE_{in situ - Fine SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,'_ubRMSE_REMEDHUS'];
saveas(gcf,fullPath,'tif');