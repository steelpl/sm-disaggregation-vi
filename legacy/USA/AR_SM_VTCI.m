% Scriped by : Seokhyeon Kim
% Date : 17-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';
minObs = 100; % minimum number of observations to calculate correlation coefficients
maxLags = 100;

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

VTYP = '_GRID';

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

 load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const60_1.mat')

fullPath = [SM, '_raw.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_rs = ',var_name,';']); eval(['clear ',var_name,';']);
sm_rs = sm_rs/100;

fullPath = ['VTCI_',VI,VTYP,'_COA_simplest','.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['VTCI = ',var_name,';']); eval(['clear ',var_name,';']);
    
fullPath = [VI,'_COA_smoothn_daily','.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['NDVI = ',var_name,';']); eval(['clear ',var_name,';']);

AR_SM_all = single(NaN*ones(101,233,maxLags));
AR_VTCI_all = single(NaN*ones(101,233,maxLags));
AR_NDVI_all = single(NaN*ones(101,233,maxLags));
for i = 1:size(Dataset_all,1)
    tic
    
    stn_name = Dataset_all{i, 3};
    
    row = Dataset_all{i, 1};
    col = Dataset_all{i, 2};
    smData = sm_rs(row,col,:);smData = smData(:);          
    vtciData = VTCI(row,col,:);vtciData = vtciData(:);          
    ndviData = NDVI(row,col,:);ndviData = ndviData(:);          
    
    %     if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
    %             tc(row, col) < 10 && wf(row, col) < 10
    R_SM_all = [];
    R_VTCI_all = [];
    R_NDVI_all = [];
    for lag_size = 1:maxLags
        if isnan(AR_SM_all(row,col,lag_size)) == 1
            
            % SM
            smData_1 = smData(1:end-lag_size);
            smData_2 = smData(1+lag_size:end);
            
            [R,~] = corrcoef(smData_1,smData_2, 'rows','pairwise');
            R = R(2,1);
            AR_SM_all(row,col,lag_size) = R;
            R_SM_all = [R_SM_all;R];            
            
            vtciData_1 = vtciData(1:end-lag_size);
            vtciData_2 = vtciData(1+lag_size:end);
            
            % VTCI
            [R,~] = corrcoef(vtciData_1,vtciData_2, 'rows','pairwise');
            R = R(2,1);
            AR_VTCI_all(row,col,lag_size) = R;
            R_VTCI_all = [R_VTCI_all;R];
            
            % NDVI
            ndviData_1 = ndviData(1:end-lag_size);
            ndviData_2 = ndviData(1+lag_size:end);
            
            [R,~] = corrcoef(ndviData_1,ndviData_2, 'rows','pairwise');
            R = R(2,1);
            AR_NDVI_all(row,col,lag_size) = R;
            R_NDVI_all = [R_NDVI_all;R];
            
        end
    end
    %     end
    plot(R_SM_all)
    hold on
    plot(R_VTCI_all)
    plot(R_NDVI_all)
    hold off
    
    ylim([-1,1])
    legend('Coarse SM', 'VTCI','NDVI');
    xlabel('Lags (days)');
    ylabel('Correlation coefficient');
    title('Autocorrelation Function');
    
    saveas(gcf,['ARF_figures/',stn_name,'_ARF'],'tif');
    toc
end


