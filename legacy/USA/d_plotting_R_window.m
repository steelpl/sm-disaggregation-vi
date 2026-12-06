% Scriped by : Seokhyeon Kim
% Date : 26-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

% clear; close all; clc;
% 
% inputFolder = 'Results_datasets';
% 
% % (1) RS soil moisture
% SM = 'LPRM'; % 'JAXA' or 'LPRM'
% 
% % (2) MODIS VI
% VI = 'NDVI'; % 'NDVI' or 'EVI'
% 
% outputFolder=['meanSM_window_',SM,'_',VI]; % output folder
% mkdir(['',outputFolder,'']) % make the output folder
% 
% % Loading datasets
% load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);
% 
% load([inputFolder,'/','meanSM_',SM,'_',VI,'_new.mat']);
% % load(['Results_',SM,'_',VI,'.mat']);
% load('Results_MED_LPRM_NDVI_MEM_const40_1.mat')
% 
% parfor i = 1:size(Dataset_all,1)
%     
%     ROW = Dataset_all{i, 1};
%     COL = Dataset_all{i, 2};
%     
%     Rc = Dataset_all{i, 9}; Rc = round(Rc,2);
%     Rf = Dataset_all{i, 10}; Rf = round(Rf,2);
%     
%     tempmeanSM = meanSM_all(ROW,COL,:); tempmeanSM = tempmeanSM(:);    
% %     Rabs = abs(tempRsquared);
%     [maxmeanSM,k] = max(tempmeanSM);
%     maxmeanSMs = tempmeanSM(k);
%     
%     if isnan(maxmeanSMs) ~= 1
%         plot(tempmeanSM);
%         hold on
%         [~, ~] = findinflections(1,tempmeanSM);
% %         p1 = plot(k, maxLs,'k+','LineWidth',3,'MarkerSize',15);
%         hold off
%         
%         set(gca,'xlim',[0 100],'ylim',[0 0.8]);
%         set(gca,'Xtick',0:10:100);
%         set(gca,'Ytick',0:0.2:0.8);
%         grid on
%         
% %         title([Dataset_all{i, 3},'_',SM,'_',VI,' (Rc = ',num2str(Rc),' Rf = ',num2str(Rf),')'],'interpreter','none');
%         
%         xlabel ('Moving windows (days)');
%         ylabel ('meanSM_{20140101}');
%         
% %         hleg = legend(p1,'optimal window k','Location','southeast');
%         
%         %     waitforbuttonpress
%         
%         saveas(gcf,[outputFolder,'/',Dataset_all{i, 3}],'tif');
%     end
%     
% end

% clear; close all; clc;
% 
% inputFolder = 'Results_datasets';
% 
% % (1) RS soil moisture
% SM = 'LPRM'; % 'JAXA' or 'LPRM'
% 
% % (2) MODIS VI
% VI = 'NDVI'; % 'NDVI' or 'EVI'
% 
% outputFolder=['L_window_',SM,'_',VI]; % output folder
% mkdir(['',outputFolder,'']) % make the output folder
% 
% % Loading datasets
% load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);
% 
% load([inputFolder,'/','L_',SM,'_',VI,'_new.mat']);
% % load(['Results_',SM,'_',VI,'.mat']);
% load('Results_MED_LPRM_NDVI_MEM_const40_1.mat')
% 
% parfor i = 1:size(Dataset_all,1)
%     
%     ROW = Dataset_all{i, 1};
%     COL = Dataset_all{i, 2};
%     
%     Rc = Dataset_all{i, 9}; Rc = round(Rc,2);
%     Rf = Dataset_all{i, 10}; Rf = round(Rf,2);
%     
%     tempL = L_all(ROW,COL,:); tempL = tempL(:);    
% %     Rabs = abs(tempRsquared);
%     [maxL,k] = max(tempL);
%     maxLs = tempL(k);
%     
%     if isnan(maxLs) ~= 1
%         plot(tempL);
%         hold on
%         [~, ~] = findinflections(1,tempL);
% %         p1 = plot(k, maxLs,'k+','LineWidth',3,'MarkerSize',15);
%         hold off
%         
%         set(gca,'xlim',[0 100],'ylim',[0 2]);
%         set(gca,'Xtick',0:10:100);
%         set(gca,'Ytick',0:0.4:2);
%         grid on
%         
% %         title([Dataset_all{i, 3},'_',SM,'_',VI,' (Rc = ',num2str(Rc),' Rf = ',num2str(Rf),')'],'interpreter','none');
%         
%         xlabel ('Moving windows (days)');
%         ylabel ('L_{avg SM-VI}');
%         
% %         hleg = legend(p1,'optimal window k','Location','southeast');
%         
%         %     waitforbuttonpress
%         
%         saveas(gcf,[outputFolder,'/',Dataset_all{i, 3}],'tif');
%     end
%     
% end

clear; close all; clc;

inputFolder = 'Results_datasets';

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

outputFolder=['Rsquared_window_',SM,'_',VI,'_VTCI']; % output folder
mkdir(['',outputFolder,'']) % make the output folder

% Loading datasets
load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);

load([inputFolder,'/','Rsquared_LPRM_NDVI_VTCI_GRID_new.mat']);
% load(['Results_',SM,'_',VI,'.mat']);
 load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const10_1.mat')

rsquares = [];
for i = 1:size(Dataset_all,1)
    
    ROW = Dataset_all{i, 1};
    COL = Dataset_all{i, 2};
    
    Rc = Dataset_all{i, 9}; Rc = round(Rc,2);
    Rf = Dataset_all{i, 10}; Rf = round(Rf,2);
    
    tempRsquared = Rsquared_all(ROW,COL,:); tempRsquared = tempRsquared(:);    
%     Rabs = abs(tempRsquared);
    [maxRsquared,k] = max(tempRsquared);
    maxRs = tempRsquared(k);
    
    if isnan(maxRs) ~= 1
        rsquares = [rsquares;maxRs];
        plot(tempRsquared);
        hold on
        [~, ~] = findinflections(1,tempRsquared);
        p1 = plot(k, maxRs,'k+','LineWidth',3,'MarkerSize',15);
        hold off
        
        set(gca,'xlim',[0 100],'ylim',[0 0.8]);
        set(gca,'Xtick',0:20:100);
        set(gca,'Ytick',0:0.2:0.8);
        grid on
        
        title([Dataset_all{i, 3},'_',SM,'_',VI,' (Rc = ',num2str(Rc),' Rf = ',num2str(Rf),')'],'interpreter','none');
        
        xlabel ('Moving windows (days)');
        ylabel ('Rsquared_{avg SM-VTCI}');
        
        hleg = legend(p1,'optimal window k','Location','southeast');
        
        %     waitforbuttonpress
        
        saveas(gcf,[outputFolder,'/',Dataset_all{i, 3}],'tif');
    end
    
end

% [maxRreal,maxIdxreal] = max(R_smooth,[],3);
% maxIdxreal(coastIdx~=1 | isnan(maxRreal)==1) = NaN;
% 
% nonNanIdx = (1:101*233)';
% nonNanIdx(find(isnan(maxRreal(:)) == 1 | coastIdx(:) ~=1),:) = [];
% 
% noSamples = 100;
% chosenIdx = randsample(nonNanIdx,noSamples);

%     [row, col] = ind2sub([101, 233], chosenIdx(i,1));
