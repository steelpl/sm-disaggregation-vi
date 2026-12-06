% for NDVI
clear; close all; clc

load('LPRM_raw.mat') % 'sm'
load('NDVI_COA_smoothn_daily.mat') % 'ndvi'

% To make the list of date from date to date
from_year = 2010; to_year = 2020;
date_list = FUN_GenDateList(from_year, to_year);

% Start date of timeseries
startDate = 20120801; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20151231; % Input End Date
endInd = find(endDate == date_list(:,1));
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of satellite data and generate datenumber
startIdx = find(20130101 == date_list_selected(:,1));
endIdx = find(20151231 == date_list_selected(:,1));

R_all = [];
for i = startIdx:endIdx
    
    tempSM = sm(:,:,i); tempSM = tempSM(:);
    tempVI = ndvi(:,:,i); tempVI = tempVI(:);
    
    [tempR,~] = corrcoef(tempSM, tempVI, 'rows','pairwise');
    tempR = tempR(2,1);
    
    R_all = [R_all;tempR];    
    
end    

mean_R_all = nanmean(R_all(:));
std_R_all = nanstd(R_all(:));

h_R_all = histogram(R_all(:),100,...
    'EdgeColor','k','FaceColor','k');
hold on
p1 = plot([mean_R_all, mean_R_all], [0, 21],'r-','Linewidth',2);

hold off

xlabel ('R_{SM-NDVI}');
ylabel ('Number of days');

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',20)

hleg = legend(p1,['Mean of R (',num2str(round(mean_R_all,2)),')']);    

set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Interpreter', 'none','Location','northeast',...
    'fontSize',10);

xlim([-0.5, 1]); ylim([0, 35]);

saveas(gcf,'Results_figures/histogramSpatialR_ndvi','fig');    
saveas(gcf,'Results_figures/histogramSpatialR_ndvi','tif');


% % for VTCI
% clear; close all; clc
% 
% load('LPRM_raw.mat') % 'sm'
% load('VTCI_NDVI_GRID_COA.mat') % 'vtci'
% 
% % To make the list of date from date to date
% from_year = 2010; to_year = 2020;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% % Start date of timeseries
% startDate = 20120801; % Input Start Date
% startInd = find(startDate == date_list(:,1));
% 
% % End date of timeseries
% endDate = 20151231; % Input End Date
% endInd = find(endDate == date_list(:,1));
% date_list_selected = date_list(startInd:endInd,:);
% 
% % Start and end date of satellite data and generate datenumber
% startIdx = find(20130101 == date_list_selected(:,1));
% endIdx = find(20151231 == date_list_selected(:,1));
% 
% R_all = [];
% for i = startIdx:endIdx
%     
%     tempSM = sm(:,:,i); tempSM = tempSM(:);
%     tempVTCI = vtci(:,:,i); tempVTCI = tempVTCI(:);
%     
%     [tempR,~] = corrcoef(tempSM, tempVTCI, 'rows','pairwise');
%     tempR = tempR(2,1);
%     
%     R_all = [R_all;tempR];    
%     
% end    
% 
% mean_R_all = nanmean(R_all(:));
% std_R_all = nanstd(R_all(:));
% 
% h_R_all = histogram(R_all(:),100,...
%     'EdgeColor','k','FaceColor','k');
% hold on
% p1 = plot([mean_R_all, mean_R_all], [0, 16],'r-','Linewidth',2);
% 
% hold off
% 
% xlabel ('R_{SM-VTCI}');
% ylabel ('Number of days');
% 
% set(gca,'fontsize',20);
% set(findall(gcf,'-property','FontSize'),'FontSize',20)
% 
% hleg = legend(p1,['Mean of R (',num2str(round(mean_R_all,2)),')']);    
% 
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Interpreter', 'none','Location','northeast',...
%     'fontSize',10);
% 
% xlim([-0.5, 1]); ylim([0, 35]);
% 
% saveas(gcf,'Results_figures/histogramSpatialR','fig');    
% saveas(gcf,'Results_figures/histogramSpatialR','tif');