% Scriped by : Seokhyeon Kim
% Date : 26-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

inputFolder = 'Results_datasets';

% (1) RS soil moisture
SM = 'JAXA'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'EVI'; % 'NDVI' or 'EVI'

outputFolder=['R_window_',SM,'_',VI]; % output folder
mkdir(['',outputFolder,'']) % make the output folder

% Loading datasets
load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);

load([inputFolder,'/','R_',SM,'_',VI,'_smooth.mat']);
load(['Results_',SM,'_',VI,'.mat']);

for i = 1:size(Dataset_all,1)
    
    ROW = Dataset_all{i, 1};
    COL = Dataset_all{i, 2};
    
    Rc = Dataset_all{i, 9}; Rc = round(Rc,2);
    Rf = Dataset_all{i, 10}; Rf = round(Rf,2);
    
    tempR = R_smooth(ROW,COL,:); tempR = tempR(:);    
    Rabs = abs(tempR);
    [maxRabs,k] = max(Rabs);
    maxR = tempR(k);
    
    if isnan(maxR) ~= 1
        plot(tempR);
        hold on
        [~, ~] = findinflections(1,tempR);
        p1 = plot(k, maxR,'k+','LineWidth',3,'MarkerSize',15);
        hold off
        
        set(gca,'xlim',[0 150],'ylim',[-1 1]);
        set(gca,'Xtick',0:10:150);
        set(gca,'Ytick',-1:0.2:1);
        grid on
        
        title([Dataset_all{i, 3},'_',SM,'_',VI,' (Rc = ',num2str(Rc),' Rf = ',num2str(Rf),')'],'interpreter','none');
        
        xlabel ('Moving windows (days)');
        ylabel ('R_{SM-VI}');
        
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
