% Scriped by : Seokhyeon Kim
% Date : 25-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

date_list = FUN_GenDateList(2010, 2020);
startInd = find(20120801 == date_list(:,1)); % Start date of timeseries
endInd = find(20151231 == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Start and end date of study period
startDate_pro_idx = find(20130101 == date_list_selected(:,1));
endDate_pro_idx = find(20151231 == date_list_selected(:,1));

load(['Results_datasets/','R_',SM,'_',VI,'_VTCI_CC_smooth.mat']);
var_name = whos('-file',['Results_datasets/','R_',SM,'_',VI,'_VTCI_CC_smooth.mat']);
var_name = var_name.name; eval(['Rs = ',var_name,';']); eval(['clear ',var_name,';']);

load([VI,'_coarse_daily.mat'])
var_name = whos('-file',[VI,'_coarse_daily.mat']);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
vi_coarse(:,:,1:startDate_pro_idx-1) = [];

load('ERA_st.mat')
var_name = whos('-file','ERA_st.mat');
var_name = var_name.name; eval(['lst = ',var_name,';']); eval(['clear ',var_name,';']);
lst(:,:,1:startDate_pro_idx-1) = [];

load('LPRM_od6.mat')
var_name = whos('-file','LPRM_od6.mat');
var_name = var_name.name; eval(['od6 = ',var_name,';']); eval(['clear ',var_name,';']);

inputFolder = ['FINE_SM_',SM,'_',VI,'_VTCI_CC']; % 

folderList = dir(inputFolder);
no_cases = length(folderList);

fileList = cell(no_cases-2,1);
for i=3:no_cases
    fileList(i-2,1) = cellstr(folderList(i).name);
    
end

no_cases = length(fileList);
Dataset_all ={};
Networks_all = {};
for i=1:no_cases
    checkFileName = char(fileList{i,1});
    
    formatSpec = '%s %s';
    Details = textscan(checkFileName, formatSpec,...
        'Delimiter', '.');
    formatSpec = '%s %d8 %s %d8';
    Details = textscan(char(Details{1, 1}), formatSpec,...
        'Delimiter', '_');
    
    ROW_no = double(Details{1,2}); COL_no = double(Details{1,4});
    
    tempR = Rs(ROW_no,COL_no,:); tempR = tempR(:);
    Rabs = abs(tempR); [maxRabs,k] = max(Rabs); maxR = tempR(k);
    
    fullFileName = [inputFolder,'/',checkFileName];
    load(fullFileName); % DataSet
    [no_substns, ~] = size(DataSet);
    
    for  sub_stn=1:no_substns
        
        if isnan(maxR) ~= 1
            
            tempLst = lst(ROW_no,COL_no,:); tempLst = tempLst(:);
            tempVi = vi_coarse(ROW_no,COL_no,:); tempVi = tempVi(:);
            tempOd6 = od6(ROW_no,COL_no,:); tempOd6 = tempOd6(:);
            
            tempDataset = DataSet{sub_stn, 17};
            tempDataset = [tempDataset, tempLst, tempVi,tempOd6];
            [any_nan_rows, ~] = find(isnan(tempDataset));
            tempDataset(any_nan_rows,2:end) = NaN;
            
            nr_nonnan = ~isnan(tempDataset(:,2));
            nr_nonnan = sum(nr_nonnan); % number of paired data
            
            % Station information
            stn_name = DataSet{sub_stn,1};
            formatSpec = '%s';
            Networks = textscan(stn_name, formatSpec,...
                'Delimiter', '_');
            Networks = Networks{1, 1}{1, 1};
            Networks_all = [Networks_all;Networks];
            
            stn_lat = DataSet{sub_stn,2};
            stn_lon = DataSet{sub_stn,3};
            stn_ele = DataSet{sub_stn,12};
            stn_dth = DataSet{sub_stn,13};
            
            stn_infrom = {ROW_no,COL_no,...
                stn_name, stn_lat,stn_lon,stn_ele,stn_dth};
            
            dateNum = tempDataset(:,1); % 1: Date number
            sm_insitu = tempDataset(:,2); % 2: In-situ
            sm_coarse = tempDataset(:,3); % 3: Coarse SM
            sm_fine = tempDataset(:,4); % 4: Fine SM
            lst_coarse = tempDataset(:,5); % 5: LPRM lst
            mean_lst_coarse  = nanmean(lst_coarse);
            vi_stn = tempDataset(:,6); % 6: Coarse VI
            mean_vi_coarse  = nanmean(vi_stn);
            od_stn = tempDataset(:,7); % 7: optical depth C-band
            mean_od6  = nanmean(od_stn);
            
            % Correlation coefficients
            [corr_coarse,~] = corrcoef(sm_insitu, sm_coarse,'rows','pairwise');
            corr_coarse = corr_coarse(2,1);
            
            [corr_fine,~] = corrcoef(sm_insitu, sm_fine,'rows','pairwise');
            corr_fine = corr_fine(2,1);
            
            % RMSE
            rmse_coarse = sqrt(nanmean((sm_insitu - sm_coarse).^2));
            rmse_fine = sqrt(nanmean((sm_insitu - sm_fine).^2));
            
            % positiveCorr
            positiveCorr = DataSet{sub_stn,14};
            
            temp = [stn_infrom,... % 1 to 7
                nr_nonnan,... % 8
                corr_coarse, corr_fine,... % 9 to 10
                rmse_coarse, rmse_fine,... % 11 to 12
                positiveCorr,...% 13
                mean_lst_coarse, mean_vi_coarse, mean_od6,k,maxR,... % 14 to 18
                [dateNum,sm_insitu,sm_coarse,sm_fine,lst_coarse,vi_stn]]; % 19
            
            Dataset_all = [Dataset_all;temp];
            
        end
    end
end

save_filename = ['Results_',SM,'_',VI,'_VTCI_CC.mat'];
save(save_filename,'Dataset_all','-v7.3');% to be edited

%% Coarse vs fine SM (with CORR)

x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)
c = cell2mat(Dataset_all(:,18)); % condition

figure; whitebg([1 1 1]);

h1 = plot([0 1],[0 1],'k-.','linewidth',1);
hold on
scatter(x,y,[],c,'filles','o')

mdl = fitlm(x,y);
y_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*x;
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
hold off

map = cbrewer('div', 'RdYlBu', 20);
colormap(map)
caxis([-1 1])
cbar = colorbar('Ticks',[-1:0.2:1]);
ylabel(cbar, 'R_{SM-VI}');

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

title([SM,'_',VI],'interpreter','none');

xlabel ('R_{insitu-coarse}');
ylabel ('R_{insitu-fine}');

hleg = legend([h1,h2],'1:1 line','Linear regression',...
    'Location','northwest');

set(findall(gcf,'-property','FontSize'),'FontSize',15)

saveas(gcf,['Results_figures/','R_',SM,'_',VI,'_VTCI_CC'],'fig');
saveas(gcf,['Results_figures/','R_',SM,'_',VI,'_VTCI_CC'],'tif');

%% Coarse vs fine SM (with RMSE)

x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
y = cell2mat(Dataset_all(:,12)); % corr(in-situ, sm_fine)
c = cell2mat(Dataset_all(:,18)); % condition

figure; whitebg([1 1 1]);

h1 = plot([0 1],[0 1],'k-.','linewidth',1);
hold on
scatter(x,y,[],c,'filles','o')

mdl = fitlm(x,y);
y_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*x;
[xx,ind] = sort(x);
h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
hold off

map = cbrewer('div', 'RdYlBu', 20);
colormap(map)
caxis([-1 1])
cbar = colorbar('Ticks',[-1:0.2:1]);
ylabel(cbar, 'R_{SM-VI}');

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

title([SM,'_',VI],'interpreter','none');

xlabel ('R_{insitu-coarse}');
ylabel ('R_{insitu-fine}');

hleg = legend([h1,h2],'1:1 line','Linear regression',...
    'Location','northwest');

set(findall(gcf,'-property','FontSize'),'FontSize',15)

saveas(gcf,['Results_figures/','RMSE_',SM,'_',VI,'_VTCI_CC'],'fig');
saveas(gcf,['Results_figures/','RMSE_',SM,'_',VI,'_VTCI_CC'],'tif');