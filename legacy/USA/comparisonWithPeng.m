
clear all; close all; clc

load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const40.mat')
myMethod = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_const40.mat')
yourMethod = Dataset_all;

x = cell2mat(myMethod(:,10)); % corr(in-situ, sm_fine)
y = cell2mat(yourMethod(:,10)); % corr(in-situ, sm_fine)
c = cell2mat(myMethod(:,18)); % condition

figure; whitebg([1 1 1]);

h1 = plot([0 1],[0 1],'k-.','linewidth',1);
hold on
scatter(x,y,[],c,'filles','o')

mdl = fitlm(x,y);
y_hat = predict(mdl,x);%table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*x;
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
hold off

map = cbrewer('div', 'RdYlBu', 20);
colormap(map)
caxis([-1 1])
cbar = colorbar('Ticks',[-1:0.2:1]);
ylabel(cbar, ['R_{25 km SM-VTCI}']);

xlabel ('R_{my method}');
ylabel ('R_{your method}');

set(gca,'xlim',[0 1],'ylim',[0 1]);
set(gca,'Xtick',0:0.1:1.0);
set(gca,'Ytick',0:0.1:1.0);

ax = gca;
ax.XTickLabel = {[]};
ax.XTickLabel = {'0.0', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};

ax.YTickLabel = {[]};
ax.YTickLabel = {'', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
grid on

axis square


title('Mine vs. Yours','interpreter','none');


hleg = legend([h1,h2],'1:1 line','Linear regression',...
    'Location','northwest');

set(findall(gcf,'-property','FontSize'),'FontSize',15)