% Scriped by : Seokhyeon Kim
% Date : 06-01-2017
% Matlab version : R2016b
% Objectives : to plot SM disaggregation results

%% Coarse vs fine SM (1:1 plots)

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
CNT = [];%'_USA'; % '_CONST', '_USA', or []
load(['Results_REMEDHUS_',RES,CNT,'.mat'])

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

fullPath = ['Results_figures/',RES,CNT,'_MET_R'];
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

set(gca,'xlim',[0 0.5],'ylim',[0 0.5]);
set(gca,'Xtick',0:0.1:0.5);
set(gca,'Ytick',0:0.1:0.5);

grid on
axis square

xlabel ('RMSE_{in-situ - CCI SM}'); ylabel ('RMSE_{in-situ - Disaggregated SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,CNT,'_MET_RMSE'];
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

fullPath = ['Results_figures/',RES,CNT,'_MET_Bias'];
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
plot(xx,y_hat(ind),'b--','linewidth',1);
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

xlabel ('ubRMSE_{in-situ - CCI SM}'); ylabel ('ubRMSE_{in-situ - Disaggregated SM}');
set(findall(gcf,'-property','FontSize'),'FontSize',15)

fullPath = ['Results_figures/',RES,CNT,'_MET_ubRMSE'];
saveas(gcf,fullPath,'tif');

%% Boxplot of Metrics_2

close all; clc

CNT = [];%'_USA'; % '_CONST', '_USA', or []

load(['Results_REMEDHUS_MED',CNT,'.mat'])
myResults_MED = Dataset_all;

load(['Results_REMEDHUS_FINE',CNT,'.mat'])
myResults_FINE = Dataset_all;

% R dataset
R_coarse = cell2mat(myResults_MED(:,9));
R_MED = cell2mat(myResults_MED(:,10));
R_Fine = cell2mat(myResults_FINE(:,10));

size_max = max([size(R_coarse,1), size(R_MED,1),size(R_Fine,1)]);
R_all = NaN(size_max,3);
R_all(1:size(R_coarse,1),1) = R_coarse;
R_all(1:size(R_MED,1),2) = R_MED;
R_all(1:size(R_Fine,1),3) = R_Fine;

% RMSE dataset
RMSE_coarse = cell2mat(myResults_MED(:,11));
RMSE_MED = cell2mat(myResults_MED(:,12));
RMSE_Fine = cell2mat(myResults_FINE(:,12));

size_max = max([size(RMSE_coarse,1), size(RMSE_MED,1),size(RMSE_Fine,1)]);
RMSE_all = NaN(size_max,3);
RMSE_all(1:size(RMSE_coarse,1),1) = RMSE_coarse;
RMSE_all(1:size(RMSE_MED,1),2) = RMSE_MED;
RMSE_all(1:size(RMSE_Fine,1),3) = RMSE_Fine;

% Bias dataset
Bias_coarse = cell2mat(myResults_MED(:,13));
Bias_MED = cell2mat(myResults_MED(:,14));
Bias_Fine = cell2mat(myResults_FINE(:,14));

size_max = max([size(Bias_coarse,1), size(Bias_MED,1),size(Bias_Fine,1)]);
Bias_all = NaN(size_max,3);
Bias_all(1:size(Bias_coarse,1),1) = Bias_coarse;
Bias_all(1:size(Bias_MED,1),2) = Bias_MED;
Bias_all(1:size(Bias_Fine,1),3) = Bias_Fine;

% ubRMSE dataset
ubRMSE_coarse = cell2mat(myResults_MED(:,15));
ubRMSE_MED = cell2mat(myResults_MED(:,16));
ubRMSE_Fine = cell2mat(myResults_FINE(:,16));

size_max = max([size(ubRMSE_coarse,1), size(ubRMSE_MED,1),size(ubRMSE_Fine,1)]);
ubRMSE_all = NaN(size_max,3);
ubRMSE_all(1:size(ubRMSE_coarse,1),1) = ubRMSE_coarse;
ubRMSE_all(1:size(ubRMSE_MED,1),2) = ubRMSE_MED;
ubRMSE_all(1:size(ubRMSE_Fine,1),3) = ubRMSE_Fine;


figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

% R
subplot(1,4,1)
boxplot(R_all);
s1 = sprintf('0.25%c', char(176));
s2 = sprintf('0.05%c', char(176));
s3 = sprintf('0.01%c', char(176));
set(gca,'XTickLabel',{s1,s2,s3})  

delete(findobj(gca,'tag','Outliers'));

ylabel('R') 
% set(gca,'ylim',[-0.1, 1]); 
% set(gca,'Ytick',0:0.2:1);
axis square

% Bias
subplot(1,4,2)
boxplot(Bias_all);
s1 = sprintf('0.25%c', char(176));
s2 = sprintf('0.05%c', char(176));
s3 = sprintf('0.01%c', char(176));
set(gca,'XTickLabel',{s1,s2,s3})  

delete(findobj(gca,'tag','Outliers'));

ylabel(['Bias (','m^3','/','m^3',')'])
% set(gca,'ylim',[-0.21, 0.2]); 
% set(gca,'Ytick',-0.2:0.1:0.2);
axis square

% RMSE
subplot(1,4,3)
boxplot(RMSE_all);
s1 = sprintf('0.25%c', char(176));
s2 = sprintf('0.05%c', char(176));
s3 = sprintf('0.01%c', char(176));
set(gca,'XTickLabel',{s1,s2,s3})  

delete(findobj(gca,'tag','Outliers'));

ylabel(['RMSE (','m^3','/','m^3',')'])
% set(gca,'ylim',[0, 0.2]); 
% set(gca,'Ytick',0:0.05:0.2);
axis square

% ubRMSE
subplot(1,4,4)
boxplot(ubRMSE_all);
s1 = sprintf('0.25%c', char(176));
s2 = sprintf('0.05%c', char(176));
s3 = sprintf('0.01%c', char(176));
set(gca,'XTickLabel',{s1,s2,s3})  

delete(findobj(gca,'tag','Outliers'));

ylabel(['ubRMSE (','m^3','/','m^3',')'])
% set(gca,'ylim',[0, 0.13]); 
% set(gca,'Ytick',0:0.02:0.12);
axis square

saveas(gcf,['Results_figures/','MED_FINE_MET_all_matrics_2',CNT],'tif');

%% Boxplot of Parameters

clear; clc

RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'
CNT = []; % '_CONST', '_USA', or []
load(['Results_REMEDHUS_',RES,CNT,'.mat']) 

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

% delete(findobj(gca,'tag','Outliers'));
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

% delete(findobj(gca,'tag','Outliers'));
ylabel('Maximum R^{2}')
axis square

% Optimal L
subplot(1,4,4)
boxplot(opt_L); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

% delete(findobj(gca,'tag','Outliers'));
ylabel('Linear coeff. (L)')
% set(gca,'ylim',[-0.31, 0.41]); 
% set(gca,'Ytick',-0.3:0.1:0.40);
axis square

saveas(gcf,['Results_figures/',RES,'_MET_all_parameters'],'tif');