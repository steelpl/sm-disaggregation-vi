clear; close all; clc

%% Coarse SM

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
myResults1_coarse = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_2.mat')
myResults2_coarse = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_4.mat')
myResults4_coarse = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_8.mat')
myResults8_coarse = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_16.mat')
myResults16_coarse = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_32.mat')
myResults32_coarse = Dataset_all;

R_1_coarse = cell2mat(myResults1_coarse(:,9)); 
R_2_coarse = cell2mat(myResults2_coarse(:,9)); 
R_4_coarse = cell2mat(myResults4_coarse(:,9)); 
R_8_coarse = cell2mat(myResults8_coarse(:,9)); 
R_16_coarse = cell2mat(myResults16_coarse(:,9)); 
R_32_coarse = cell2mat(myResults32_coarse(:,9)); 

% RMSE
RMSE_1_coarse = cell2mat(myResults1_coarse(:,11)); 
RMSE_2_coarse = cell2mat(myResults2_coarse(:,11)); 
RMSE_4_coarse = cell2mat(myResults4_coarse(:,11)); 
RMSE_8_coarse = cell2mat(myResults8_coarse(:,11)); 
RMSE_16_coarse = cell2mat(myResults16_coarse(:,11)); 
RMSE_32_coarse = cell2mat(myResults32_coarse(:,11)); 

% Bias
Bias_1_coarse = cell2mat(myResults1_coarse(:,13)); 
Bias_2_coarse = cell2mat(myResults2_coarse(:,13)); 
Bias_4_coarse = cell2mat(myResults4_coarse(:,13)); 
Bias_8_coarse = cell2mat(myResults8_coarse(:,13)); 
Bias_16_coarse = cell2mat(myResults16_coarse(:,13)); 
Bias_32_coarse = cell2mat(myResults32_coarse(:,13)); 

% ubRMSE
ubRMSE_1_coarse = cell2mat(myResults1_coarse(:,15)); 
ubRMSE_2_coarse = cell2mat(myResults2_coarse(:,15)); 
ubRMSE_4_coarse = cell2mat(myResults4_coarse(:,15)); 
ubRMSE_8_coarse = cell2mat(myResults8_coarse(:,15)); 
ubRMSE_16_coarse = cell2mat(myResults16_coarse(:,15)); 
ubRMSE_32_coarse = cell2mat(myResults32_coarse(:,15)); 

%% Time-dependent

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
myResults1_TD = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_2.mat')
myResults2_TD = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_4.mat')
myResults4_TD = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_8.mat')
myResults8_TD = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_16.mat')
myResults16_TD = Dataset_all;

load('Results_MED_LPRM_NDVI_MEM_const10_32.mat')
myResults32_TD = Dataset_all;

% R
R_1_TD = cell2mat(myResults1_TD(:,10)); 
R_2_TD = cell2mat(myResults2_TD(:,10)); 
R_4_TD = cell2mat(myResults4_TD(:,10)); 
R_8_TD = cell2mat(myResults8_TD(:,10)); 
R_16_TD = cell2mat(myResults16_TD(:,10)); 
R_32_TD = cell2mat(myResults32_TD(:,10)); 

% RMSE
RMSE_1_TD = cell2mat(myResults1_TD(:,12)); 
RMSE_2_TD = cell2mat(myResults2_TD(:,12)); 
RMSE_4_TD = cell2mat(myResults4_TD(:,12)); 
RMSE_8_TD = cell2mat(myResults8_TD(:,12)); 
RMSE_16_TD = cell2mat(myResults16_TD(:,12)); 
RMSE_32_TD = cell2mat(myResults32_TD(:,12)); 

% Bias
Bias_1_TD = cell2mat(myResults1_TD(:,14)); 
Bias_2_TD = cell2mat(myResults2_TD(:,14)); 
Bias_4_TD = cell2mat(myResults4_TD(:,14)); 
Bias_8_TD = cell2mat(myResults8_TD(:,14)); 
Bias_16_TD = cell2mat(myResults16_TD(:,14)); 
Bias_32_TD = cell2mat(myResults32_TD(:,14)); 

% ubRMSE
ubRMSE_1_TD = cell2mat(myResults1_TD(:,16)); 
ubRMSE_2_TD = cell2mat(myResults2_TD(:,16)); 
ubRMSE_4_TD = cell2mat(myResults4_TD(:,16)); 
ubRMSE_8_TD = cell2mat(myResults8_TD(:,16)); 
ubRMSE_16_TD = cell2mat(myResults16_TD(:,16)); 
ubRMSE_32_TD = cell2mat(myResults32_TD(:,16)); 

%% Time-independent

load('Results_MED_LPRM_NDVI_PRO_1.mat')
myResults1_TI_NDVI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_2.mat')
myResults2_TI_NDVI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_4.mat')
myResults4_TI_NDVI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_8.mat')
myResults8_TI_NDVI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_16.mat')
myResults16_TI_NDVI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_32.mat')
myResults32_TI_NDVI = Dataset_all;

% R
R_1_TI_NDVI = cell2mat(myResults1_TI_NDVI(:,10)); 
R_2_TI_NDVI = cell2mat(myResults2_TI_NDVI(:,10)); 
R_4_TI_NDVI = cell2mat(myResults4_TI_NDVI(:,10)); 
R_8_TI_NDVI = cell2mat(myResults8_TI_NDVI(:,10)); 
R_16_TI_NDVI = cell2mat(myResults16_TI_NDVI(:,10)); 
R_32_TI_NDVI = cell2mat(myResults32_TI_NDVI(:,10)); 

% RMSE
RMSE_1_TI_NDVI = cell2mat(myResults1_TI_NDVI(:,12)); 
RMSE_2_TI_NDVI = cell2mat(myResults2_TI_NDVI(:,12)); 
RMSE_4_TI_NDVI = cell2mat(myResults4_TI_NDVI(:,12)); 
RMSE_8_TI_NDVI = cell2mat(myResults8_TI_NDVI(:,12)); 
RMSE_16_TI_NDVI = cell2mat(myResults16_TI_NDVI(:,12)); 
RMSE_32_TI_NDVI = cell2mat(myResults32_TI_NDVI(:,12)); 

% Bias
Bias_1_TI_NDVI = cell2mat(myResults1_TI_NDVI(:,14)); 
Bias_2_TI_NDVI = cell2mat(myResults2_TI_NDVI(:,14)); 
Bias_4_TI_NDVI = cell2mat(myResults4_TI_NDVI(:,14)); 
Bias_8_TI_NDVI = cell2mat(myResults8_TI_NDVI(:,14)); 
Bias_16_TI_NDVI = cell2mat(myResults16_TI_NDVI(:,14)); 
Bias_32_TI_NDVI = cell2mat(myResults32_TI_NDVI(:,14)); 

% ubRMSE
ubRMSE_1_TI_NDVI = cell2mat(myResults1_TI_NDVI(:,16)); 
ubRMSE_2_TI_NDVI = cell2mat(myResults2_TI_NDVI(:,16)); 
ubRMSE_4_TI_NDVI = cell2mat(myResults4_TI_NDVI(:,16)); 
ubRMSE_8_TI_NDVI = cell2mat(myResults8_TI_NDVI(:,16)); 
ubRMSE_16_TI_NDVI = cell2mat(myResults16_TI_NDVI(:,16)); 
ubRMSE_32_TI_NDVI = cell2mat(myResults32_TI_NDVI(:,16)); 

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat')
myResults1_TI_VTCI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_2.mat')
myResults2_TI_VTCI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_4.mat')
myResults4_TI_VTCI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_8.mat')
myResults8_TI_VTCI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_16.mat')
myResults16_TI_VTCI = Dataset_all;

load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_32.mat')
myResults32_TI_VTCI = Dataset_all;

% R
R_1_TI_VTCI = cell2mat(myResults1_TI_VTCI(:,10)); 
R_2_TI_VTCI = cell2mat(myResults2_TI_VTCI(:,10)); 
R_4_TI_VTCI = cell2mat(myResults4_TI_VTCI(:,10)); 
R_8_TI_VTCI = cell2mat(myResults8_TI_VTCI(:,10)); 
R_16_TI_VTCI = cell2mat(myResults16_TI_VTCI(:,10)); 
R_32_TI_VTCI = cell2mat(myResults32_TI_VTCI(:,10)); 

% RMSE
RMSE_1_TI_VTCI = cell2mat(myResults1_TI_VTCI(:,12)); 
RMSE_2_TI_VTCI = cell2mat(myResults2_TI_VTCI(:,12)); 
RMSE_4_TI_VTCI = cell2mat(myResults4_TI_VTCI(:,12)); 
RMSE_8_TI_VTCI = cell2mat(myResults8_TI_VTCI(:,12)); 
RMSE_16_TI_VTCI = cell2mat(myResults16_TI_VTCI(:,12)); 
RMSE_32_TI_VTCI = cell2mat(myResults32_TI_VTCI(:,12)); 

% Bias
Bias_1_TI_VTCI = cell2mat(myResults1_TI_VTCI(:,14)); 
Bias_2_TI_VTCI = cell2mat(myResults2_TI_VTCI(:,14)); 
Bias_4_TI_VTCI = cell2mat(myResults4_TI_VTCI(:,14)); 
Bias_8_TI_VTCI = cell2mat(myResults8_TI_VTCI(:,14)); 
Bias_16_TI_VTCI = cell2mat(myResults16_TI_VTCI(:,14)); 
Bias_32_TI_VTCI = cell2mat(myResults32_TI_VTCI(:,14)); 

% ubRMSE
ubRMSE_1_TI_VTCI = cell2mat(myResults1_TI_VTCI(:,16)); 
ubRMSE_2_TI_VTCI = cell2mat(myResults2_TI_VTCI(:,16)); 
ubRMSE_4_TI_VTCI = cell2mat(myResults4_TI_VTCI(:,16)); 
ubRMSE_8_TI_VTCI = cell2mat(myResults8_TI_VTCI(:,16)); 
ubRMSE_16_TI_VTCI = cell2mat(myResults16_TI_VTCI(:,16)); 
ubRMSE_32_TI_VTCI = cell2mat(myResults32_TI_VTCI(:,16)); 

%% Combined boxplot - Coarse, TD, TI

% R dataset
size_max = max([size(R_1_coarse,1), size(R_1_TD,1),size(R_1_TI_VTCI,1),size(R_1_TI_NDVI,1) ]);


R_coarse = NaN*ones(size_max,6);
R_coarse(1:size(R_1_coarse,1),1) = R_1_coarse;
R_coarse(1:size(R_2_coarse,1),2) = R_2_coarse;
R_coarse(1:size(R_4_coarse,1),3) = R_4_coarse;
R_coarse(1:size(R_8_coarse,1),4) = R_8_coarse;
R_coarse(1:size(R_16_coarse,1),5) = R_16_coarse;
R_coarse(1:size(R_32_coarse,1),6) = R_32_coarse;

R_TD = NaN*ones(size_max,6);
R_TD(1:size(R_1_TD,1),1) = R_1_TD;
R_TD(1:size(R_2_TD,1),2) = R_2_TD;
R_TD(1:size(R_4_TD,1),3) = R_4_TD;
R_TD(1:size(R_8_TD,1),4) = R_8_TD;
R_TD(1:size(R_16_TD,1),5) = R_16_TD;
R_TD(1:size(R_32_TD,1),6) = R_32_TD;

R_TI_VTCI = NaN*ones(size_max,6);
R_TI_VTCI(1:size(R_1_TI_VTCI,1),1) = R_1_TI_VTCI;
R_TI_VTCI(1:size(R_2_TI_VTCI,1),2) = R_2_TI_VTCI;
R_TI_VTCI(1:size(R_4_TI_VTCI,1),3) = R_4_TI_VTCI;
R_TI_VTCI(1:size(R_8_TI_VTCI,1),4) = R_8_TI_VTCI;
R_TI_VTCI(1:size(R_16_TI_VTCI,1),5) = R_16_TI_VTCI;
R_TI_VTCI(1:size(R_32_TI_VTCI,1),6) = R_32_TI_VTCI;

R_TI_NDVI = NaN*ones(size_max,6);
R_TI_NDVI(1:size(R_1_TI_NDVI,1),1) = R_1_TI_NDVI;
R_TI_NDVI(1:size(R_2_TI_NDVI,1),2) = R_2_TI_NDVI;
R_TI_NDVI(1:size(R_4_TI_NDVI,1),3) = R_4_TI_NDVI;
R_TI_NDVI(1:size(R_8_TI_NDVI,1),4) = R_8_TI_NDVI;
R_TI_NDVI(1:size(R_16_TI_NDVI,1),5) = R_16_TI_NDVI;
R_TI_NDVI(1:size(R_32_TI_NDVI,1),6) = R_32_TI_NDVI;


% Bias dataset
Bias_coarse = NaN*ones(size_max,6);
Bias_coarse(1:size(Bias_1_coarse,1),1) = Bias_1_coarse;
Bias_coarse(1:size(Bias_2_coarse,1),2) = Bias_2_coarse;
Bias_coarse(1:size(Bias_4_coarse,1),3) = Bias_4_coarse;
Bias_coarse(1:size(Bias_8_coarse,1),4) = Bias_8_coarse;
Bias_coarse(1:size(Bias_16_coarse,1),5) = Bias_16_coarse;
Bias_coarse(1:size(Bias_32_coarse,1),6) = Bias_32_coarse;

Bias_TD = NaN*ones(size_max,6);
Bias_TD(1:size(Bias_1_TD,1),1) = Bias_1_TD;
Bias_TD(1:size(Bias_2_TD,1),2) = Bias_2_TD;
Bias_TD(1:size(Bias_4_TD,1),3) = Bias_4_TD;
Bias_TD(1:size(Bias_8_TD,1),4) = Bias_8_TD;
Bias_TD(1:size(Bias_16_TD,1),5) = Bias_16_TD;
Bias_TD(1:size(Bias_32_TD,1),6) = Bias_32_TD;

Bias_TI_VTCI = NaN*ones(size_max,6);
Bias_TI_VTCI(1:size(Bias_1_TI_VTCI,1),1) = Bias_1_TI_VTCI;
Bias_TI_VTCI(1:size(Bias_2_TI_VTCI,1),2) = Bias_2_TI_VTCI;
Bias_TI_VTCI(1:size(Bias_4_TI_VTCI,1),3) = Bias_4_TI_VTCI;
Bias_TI_VTCI(1:size(Bias_8_TI_VTCI,1),4) = Bias_8_TI_VTCI;
Bias_TI_VTCI(1:size(Bias_16_TI_VTCI,1),5) = Bias_16_TI_VTCI;
Bias_TI_VTCI(1:size(Bias_32_TI_VTCI,1),6) = Bias_32_TI_VTCI;

Bias_TI_NDVI = NaN*ones(size_max,6);
Bias_TI_NDVI(1:size(Bias_1_TI_NDVI,1),1) = Bias_1_TI_NDVI;
Bias_TI_NDVI(1:size(Bias_2_TI_NDVI,1),2) = Bias_2_TI_NDVI;
Bias_TI_NDVI(1:size(Bias_4_TI_NDVI,1),3) = Bias_4_TI_NDVI;
Bias_TI_NDVI(1:size(Bias_8_TI_NDVI,1),4) = Bias_8_TI_NDVI;
Bias_TI_NDVI(1:size(Bias_16_TI_NDVI,1),5) = Bias_16_TI_NDVI;
Bias_TI_NDVI(1:size(Bias_32_TI_NDVI,1),6) = Bias_32_TI_NDVI;

% RMSE dataset
RMSE_coarse = NaN*ones(size_max,6);
RMSE_coarse(1:size(RMSE_1_coarse,1),1) = RMSE_1_coarse;
RMSE_coarse(1:size(RMSE_2_coarse,1),2) = RMSE_2_coarse;
RMSE_coarse(1:size(RMSE_4_coarse,1),3) = RMSE_4_coarse;
RMSE_coarse(1:size(RMSE_8_coarse,1),4) = RMSE_8_coarse;
RMSE_coarse(1:size(RMSE_16_coarse,1),5) = RMSE_16_coarse;
RMSE_coarse(1:size(RMSE_32_coarse,1),6) = RMSE_32_coarse;

RMSE_TD = NaN*ones(size_max,6);
RMSE_TD(1:size(RMSE_1_TD,1),1) = RMSE_1_TD;
RMSE_TD(1:size(RMSE_2_TD,1),2) = RMSE_2_TD;
RMSE_TD(1:size(RMSE_4_TD,1),3) = RMSE_4_TD;
RMSE_TD(1:size(RMSE_8_TD,1),4) = RMSE_8_TD;
RMSE_TD(1:size(RMSE_16_TD,1),5) = RMSE_16_TD;
RMSE_TD(1:size(RMSE_32_TD,1),6) = RMSE_32_TD;

RMSE_TI_VTCI =NaN*ones(size_max,6);
RMSE_TI_VTCI(1:size(RMSE_1_TI_VTCI,1),1) = RMSE_1_TI_VTCI;
RMSE_TI_VTCI(1:size(RMSE_2_TI_VTCI,1),2) = RMSE_2_TI_VTCI;
RMSE_TI_VTCI(1:size(RMSE_4_TI_VTCI,1),3) = RMSE_4_TI_VTCI;
RMSE_TI_VTCI(1:size(RMSE_8_TI_VTCI,1),4) = RMSE_8_TI_VTCI;
RMSE_TI_VTCI(1:size(RMSE_16_TI_VTCI,1),5) = RMSE_16_TI_VTCI;
RMSE_TI_VTCI(1:size(RMSE_32_TI_VTCI,1),6) = RMSE_32_TI_VTCI;

RMSE_TI_NDVI = NaN*ones(size_max,6);
RMSE_TI_NDVI(1:size(RMSE_1_TI_NDVI,1),1) = RMSE_1_TI_NDVI;
RMSE_TI_NDVI(1:size(RMSE_2_TI_NDVI,1),2) = RMSE_2_TI_NDVI;
RMSE_TI_NDVI(1:size(RMSE_4_TI_NDVI,1),3) = RMSE_4_TI_NDVI;
RMSE_TI_NDVI(1:size(RMSE_8_TI_NDVI,1),4) = RMSE_8_TI_NDVI;
RMSE_TI_NDVI(1:size(RMSE_16_TI_NDVI,1),5) = RMSE_16_TI_NDVI;
RMSE_TI_NDVI(1:size(RMSE_32_TI_NDVI,1),6) = RMSE_32_TI_NDVI;

% ubRMSE dataset
ubRMSE_coarse = NaN*ones(size_max,6);
ubRMSE_coarse(1:size(ubRMSE_1_coarse,1),1) = ubRMSE_1_coarse;
ubRMSE_coarse(1:size(ubRMSE_2_coarse,1),2) = ubRMSE_2_coarse;
ubRMSE_coarse(1:size(ubRMSE_4_coarse,1),3) = ubRMSE_4_coarse;
ubRMSE_coarse(1:size(ubRMSE_8_coarse,1),4) = ubRMSE_8_coarse;
ubRMSE_coarse(1:size(ubRMSE_16_coarse,1),5) = ubRMSE_16_coarse;
ubRMSE_coarse(1:size(ubRMSE_32_coarse,1),6) = ubRMSE_32_coarse;

ubRMSE_TD = NaN*ones(size_max,6);
ubRMSE_TD(1:size(ubRMSE_1_TD,1),1) = ubRMSE_1_TD;
ubRMSE_TD(1:size(ubRMSE_2_TD,1),2) = ubRMSE_2_TD;
ubRMSE_TD(1:size(ubRMSE_4_TD,1),3) = ubRMSE_4_TD;
ubRMSE_TD(1:size(ubRMSE_8_TD,1),4) = ubRMSE_8_TD;
ubRMSE_TD(1:size(ubRMSE_16_TD,1),5) = ubRMSE_16_TD;
ubRMSE_TD(1:size(ubRMSE_32_TD,1),6) = ubRMSE_32_TD;

ubRMSE_TI_VTCI = NaN*ones(size_max,6);
ubRMSE_TI_VTCI(1:size(ubRMSE_1_TI_VTCI,1),1) = ubRMSE_1_TI_VTCI;
ubRMSE_TI_VTCI(1:size(ubRMSE_2_TI_VTCI,1),2) = ubRMSE_2_TI_VTCI;
ubRMSE_TI_VTCI(1:size(ubRMSE_4_TI_VTCI,1),3) = ubRMSE_4_TI_VTCI;
ubRMSE_TI_VTCI(1:size(ubRMSE_8_TI_VTCI,1),4) = ubRMSE_8_TI_VTCI;
ubRMSE_TI_VTCI(1:size(ubRMSE_16_TI_VTCI,1),5) = ubRMSE_16_TI_VTCI;
ubRMSE_TI_VTCI(1:size(ubRMSE_32_TI_VTCI,1),6) = ubRMSE_32_TI_VTCI;

ubRMSE_TI_NDVI = NaN*ones(size_max,6);
ubRMSE_TI_NDVI(1:size(ubRMSE_1_TI_NDVI,1),1) = ubRMSE_1_TI_NDVI;
ubRMSE_TI_NDVI(1:size(ubRMSE_2_TI_NDVI,1),2) = ubRMSE_2_TI_NDVI;
ubRMSE_TI_NDVI(1:size(ubRMSE_4_TI_NDVI,1),3) = ubRMSE_4_TI_NDVI;
ubRMSE_TI_NDVI(1:size(ubRMSE_8_TI_NDVI,1),4) = ubRMSE_8_TI_NDVI;
ubRMSE_TI_NDVI(1:size(ubRMSE_16_TI_NDVI,1),5) = ubRMSE_16_TI_NDVI;
ubRMSE_TI_NDVI(1:size(ubRMSE_32_TI_NDVI,1),6) = ubRMSE_32_TI_NDVI;

figure('units','normalized','outerposition',[0 0 1 1],'Color',[0.8 0.8 0.8]);

% R
subplot(2,2,1); 
position_C = 1:2:11;  
box_C = boxplot(R_coarse,'colors','k','positions',position_C,'width',0.2,'BoxStyle','filled','MedianStyle','target');
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hc = findobj(gca,'Tag','Box'); hc = hc(1);

hold on  

position_TI_NDVI = 1.3:2:11.3;  
box_TI = boxplot(R_TI_NDVI,'colors','g','positions',position_TI_NDVI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hi2 = findobj(gca,'Tag','Box'); hi2 = hi2(1);

position_TI_VTCI = 1.6:2:11.6;  
box_TI = boxplot(R_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hi = findobj(gca,'Tag','Box'); hi = hi(1);

position_TD = 1.9:2:11.9;  
box_TD = boxplot(R_TD,'colors','r','positions',position_TD,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hd = findobj(gca,'Tag','Box'); hd = hd(1);

hold off   % Insert texts and labels 

hleg = legend([hc, hi2, hi, hd], 'Coarse', 'TI_{NDVI}', 'TI_{VTCI}', 'TD');    
set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
    'Location','northoutside','Orientation','horizontal',...
    'fontSize',10);

ylabel('R') 

text('Position',[1,-0.2],'String','TS1') 
text('Position',[3,-0.2],'String','TS2') 
text('Position',[5,-0.2],'String','TS4')
text('Position',[7,-0.2],'String','TS8') 
text('Position',[9,-0.2],'String','TS16') 
text('Position',[11,-0.2],'String','TS32') 

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[-0.1, 1]); % optimal Ns
set(gca,'Ytick',0:0.2:1);
set(gca,'xlim',[0, 13]); % optimal Ns
% axis square
grid on

% Bias
subplot(2,2,2); 
position_C = 1:2:11;  
box_C = boxplot(Bias_coarse,'colors','k','positions',position_C,'width',0.2,'BoxStyle','filled','MedianStyle','target'); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold on  

position_TI_NDVI = 1.3:2:11.3;  
box_TI = boxplot(Bias_TI_NDVI,'colors','g','positions',position_TI_NDVI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hi2 = findobj(gca,'Tag','Box'); hi2 = hi2(1);

position_TI_VTCI = 1.6:2:11.6;  
box_TI = boxplot(Bias_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

position_TD = 1.9:2:11.9;  
box_TD = boxplot(Bias_TD,'colors','r','positions',position_TD,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

hold off   % Insert texts and labels 

ylabel(['Bias (','m^3','/','m^3',')'])

text('Position',[1,-0.68],'String','TS1') 
text('Position',[3,-0.68],'String','TS2') 
text('Position',[5,-0.68],'String','TS4')
text('Position',[7,-0.68],'String','TS8') 
text('Position',[9,-0.68],'String','TS16') 
text('Position',[11,-0.68],'String','TS32') 

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[-0.6, 0.2]); % optimal Ns
set(gca,'Ytick',-0.6:0.1:0.2);
set(gca,'xlim',[0, 13]); % optimal Ns
% axis square
grid on


% RMSE
subplot(2,2,3); 
position_C = 1:2:11;  
box_C = boxplot(RMSE_coarse,'colors','k','positions',position_C,'width',0.2,'BoxStyle','filled','MedianStyle','target'); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold on  

position_TI_NDVI = 1.3:2:11.3;  
box_TI = boxplot(RMSE_TI_NDVI,'colors','g','positions',position_TI_NDVI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hi2 = findobj(gca,'Tag','Box'); hi2 = hi2(1);

position_TI_VTCI = 1.6:2:11.6;  
box_TI = boxplot(RMSE_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

position_TD = 1.9:2:11.9; 
box_TD = boxplot(RMSE_TD,'colors','r','positions',position_TD,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold off   % Insert texts and labels 

ylabel(['RMSE (','m^3','/','m^3',')'])

text('Position',[1,-0.06],'String','TS1') 
text('Position',[3,-0.06],'String','TS2') 
text('Position',[5,-0.06],'String','TS4')
text('Position',[7,-0.06],'String','TS8') 
text('Position',[9,-0.06],'String','TS16') 
text('Position',[11,-0.06],'String','TS32') 

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[0, 0.6]); % optimal Ns
set(gca,'Ytick',0:0.1:0.6);
set(gca,'xlim',[0, 13]); % optimal Ns
% axis square
grid on

% ubRMSE
subplot(2,2,4); 
position_C = 1:2:11;  
box_C = boxplot(ubRMSE_coarse,'colors','k','positions',position_C,'width',0.2,'BoxStyle','filled','MedianStyle','target'); 
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold on  

position_TI_NDVI = 1.3:2:11.3;
box_TI = boxplot(ubRMSE_TI_NDVI,'colors','g','positions',position_TI_NDVI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hi2 = findobj(gca,'Tag','Box'); hi2 = hi2(1);

position_TI_VTCI = 1.6:2:11.6;  
box_TI = boxplot(ubRMSE_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)

position_TD = 1.9:2:11.9;
box_TD = boxplot(ubRMSE_TD,'colors','r','positions',position_TD,'width',0.2,'BoxStyle','filled','MedianStyle','target');  
set(gca,'XTickLabel',{' '})  
set(findobj(gcf,'tag', 'Whisker'),'linewidth',1)
hold off   % Insert texts and labels 

ylabel(['ubRMSE (','m^3','/','m^3',')'])

text('Position',[1,-0.03],'String','TS1') 
text('Position',[3,-0.03],'String','TS2') 
text('Position',[5,-0.03],'String','TS4')
text('Position',[7,-0.03],'String','TS8') 
text('Position',[9,-0.03],'String','TS16') 
text('Position',[11,-0.03],'String','TS32') 

h=findobj(gca,'tag','Outliers');
delete(h);

set(gca,'ylim',[0, 0.35]); % optimal Ns
set(gca,'Ytick',0:0.05:0.35);
set(gca,'xlim',[0, 13]); % optimal Ns
% axis square
grid on

saveas(gcf,['Results_figures/','all_matrics_Coarse_TD_vs_TI'],'tif');

% Paired t-test

% R
[h1,p1] = ttest(R_coarse(:,1),R_TI_NDVI(:,1));
[h2,p2] = ttest(R_coarse(:,1),R_TI_VTCI(:,1));
[h3,p3] = ttest(R_coarse(:,1),R_TD(:,1));

[h4,p4] = ttest(R_TI_NDVI(:,1),R_TI_VTCI(:,1));
[h5,p5] = ttest(R_TI_NDVI(:,1),R_TD(:,1));

[h6,p6] = ttest(R_TI_VTCI(:,1),R_TD(:,1));

[h1,h2,h3,h4,h5,h6]
[p1,p2,p3,p4,p5,p6]

% Bias
[h1,p1] = ttest(Bias_coarse(:,1),Bias_TI_NDVI(:,1));
[h2,p2] = ttest(Bias_coarse(:,1),Bias_TI_VTCI(:,1));
[h3,p3] = ttest(Bias_coarse(:,1),Bias_TD(:,1));

[h4,p4] = ttest(Bias_TI_NDVI(:,1),Bias_TI_VTCI(:,1));
[h5,p5] = ttest(Bias_TI_NDVI(:,1),Bias_TD(:,1));

[h6,p6] = ttest(Bias_TI_VTCI(:,1),Bias_TD(:,1));

[h1,h2,h3,h4,h5,h6]
[p1,p2,p3,p4,p5,p6]

%  RMSE
[h1,p1] = ttest(RMSE_coarse(:,1),RMSE_TI_NDVI(:,1));
[h2,p2] = ttest(RMSE_coarse(:,1),RMSE_TI_VTCI(:,1));
[h3,p3] = ttest(RMSE_coarse(:,1),RMSE_TD(:,1));

[h4,p4] = ttest(RMSE_TI_NDVI(:,1),RMSE_TI_VTCI(:,1));
[h5,p5] = ttest(RMSE_TI_NDVI(:,1),RMSE_TD(:,1));

[h6,p6] = ttest(RMSE_TI_VTCI(:,1),RMSE_TD(:,1));

[h1,h2,h3,h4,h5,h6]
[p1,p2,p3,p4,p5,p6]


%ubRMSE
[h1,p1] = ttest(ubRMSE_coarse(:,1),ubRMSE_TI_NDVI(:,1));
[h2,p2] = ttest(ubRMSE_coarse(:,1),ubRMSE_TI_VTCI(:,1));
[h3,p3] = ttest(ubRMSE_coarse(:,1),ubRMSE_TD(:,1));

[h4,p4] = ttest(ubRMSE_TI_NDVI(:,1),ubRMSE_TI_VTCI(:,1));
[h5,p5] = ttest(ubRMSE_TI_NDVI(:,1),ubRMSE_TD(:,1));

[h6,p6] = ttest(ubRMSE_TI_VTCI(:,1),ubRMSE_TD(:,1));

[h1,h2,h3,h4,h5,h6]
[p1,p2,p3,p4,p5,p6]

%% Compare TD with TI_NDVI and TI_VTCI

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
myResults_TD = Dataset_all;
load('Results_MED_LPRM_NDVI_PRO_1.mat')
myResults_TI_NDVI = Dataset_all;
load('Results_MED_LPRM_NDVI_PRO_VTCI_GRID_1.mat')
myResults_TI_VTCI = Dataset_all;

x = cell2mat(myResults_TD(:,9)); 
y1 = cell2mat(myResults_TI_NDVI(:,10)); 
y2 = cell2mat(myResults_TI_VTCI(:,10)); 
y3 = cell2mat(myResults_TD(:,10)); 

figure;
whitebg([1 1 1]);

plot(x,y1,'g+','markersize',3);
hold on
mdl = fitlm(x,y1,'linear','RobustOpts','on');
y1_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*x;
plot(x,y1_hat,'g--','linewidth',0.1);

plot(x,y2,'b+','markersize',3);
mdl = fitlm(x,y2,'linear','RobustOpts','on');
y2_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*x;
plot(x,y2_hat,'b--','linewidth',0.1);

plot(x,y3,'r+','markersize',3);
mdl = fitlm(x,y2,'linear','RobustOpts','on');
y2_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*x;
plot(x,y2_hat,'r--','linewidth',0.1);

plot([0 1],[0 1],'k-.');
xlabel('R of TD'); ylabel(['R of TI_{NDVI}', ' or ', 'TI_{VTCI}']);
set(gca,'xlim',[0 1],'ylim',[0 1]);
legend('JAXA-COMBINED','JAXA-COMBINED-Reg.','LPRM-COMBINED','LPRM-COMBINED-Reg.',...
    'Location','northwest');


% %% Combined boxplot - TD, TI
% 
% % R dataset
% R_TD = NaN*ones(size(R_1_TD,1),6);
% R_TD(:,1) = R_1_TD;
% R_TD(1:size(R_2_TD,1),2) = R_2_TD;
% R_TD(1:size(R_4_TD,1),3) = R_4_TD;
% R_TD(1:size(R_8_TD,1),4) = R_8_TD;
% 
% R_TI_VTCI = NaN*ones(size(R_1_TI_VTCI,1),6);
% R_TI_VTCI(:,1) = R_1_TI_VTCI;
% R_TI_VTCI(1:size(R_2_TI_VTCI,1),2) = R_2_TI_VTCI;
% R_TI_VTCI(1:size(R_4_TI_VTCI,1),3) = R_4_TI_VTCI;
% R_TI_VTCI(1:size(R_8_TI_VTCI,1),4) = R_8_TI_VTCI;
% 
% % Bias dataset
% Bias_TD = NaN*ones(size(Bias_1_TD,1),6);
% Bias_TD(:,1) = Bias_1_TD;
% Bias_TD(1:size(Bias_2_TD,1),2) = Bias_2_TD;
% Bias_TD(1:size(Bias_4_TD,1),3) = Bias_4_TD;
% Bias_TD(1:size(Bias_8_TD,1),4) = Bias_8_TD;
% 
% Bias_TI_VTCI = NaN*ones(size(Bias_1_TI_VTCI,1),6);
% Bias_TI_VTCI(:,1) = Bias_1_TI_VTCI;
% Bias_TI_VTCI(1:size(Bias_2_TI_VTCI,1),2) = Bias_2_TI_VTCI;
% Bias_TI_VTCI(1:size(Bias_4_TI_VTCI,1),3) = Bias_4_TI_VTCI;
% Bias_TI_VTCI(1:size(Bias_8_TI_VTCI,1),4) = Bias_8_TI_VTCI;
% 
% % RMSE dataset
% RMSE_TD = NaN*ones(size(RMSE_1_TD,1),6);
% RMSE_TD(:,1) = RMSE_1_TD;
% RMSE_TD(1:size(RMSE_2_TD,1),2) = RMSE_2_TD;
% RMSE_TD(1:size(RMSE_4_TD,1),3) = RMSE_4_TD;
% RMSE_TD(1:size(RMSE_8_TD,1),4) = RMSE_8_TD;
% 
% RMSE_TI_VTCI = NaN*ones(size(RMSE_1_TI_VTCI,1),6);
% RMSE_TI_VTCI(:,1) = RMSE_1_TI_VTCI;
% RMSE_TI_VTCI(1:size(RMSE_2_TI_VTCI,1),2) = RMSE_2_TI_VTCI;
% RMSE_TI_VTCI(1:size(RMSE_4_TI_VTCI,1),3) = RMSE_4_TI_VTCI;
% RMSE_TI_VTCI(1:size(RMSE_8_TI_VTCI,1),4) = RMSE_8_TI_VTCI;
% 
% % RMSE dataset
% ubRMSE_TD = NaN*ones(size(ubRMSE_1_TD,1),6);
% ubRMSE_TD(:,1) = ubRMSE_1_TD;
% ubRMSE_TD(1:size(ubRMSE_2_TD,1),2) = ubRMSE_2_TD;
% ubRMSE_TD(1:size(ubRMSE_4_TD,1),3) = ubRMSE_4_TD;
% ubRMSE_TD(1:size(ubRMSE_8_TD,1),4) = ubRMSE_8_TD;
% 
% ubRMSE_TI_VTCI = NaN*ones(size(ubRMSE_1_TI_VTCI,1),6);
% ubRMSE_TI_VTCI(:,1) = ubRMSE_1_TI_VTCI;
% ubRMSE_TI_VTCI(1:size(ubRMSE_2_TI_VTCI,1),2) = ubRMSE_2_TI_VTCI;
% ubRMSE_TI_VTCI(1:size(ubRMSE_4_TI_VTCI,1),3) = ubRMSE_4_TI_VTCI;
% ubRMSE_TI_VTCI(1:size(ubRMSE_8_TI_VTCI,1),4) = ubRMSE_8_TI_VTCI;
% 
% figure('units','normalized','outerposition',[0 0 1 1]);
% 
% % R
% subplot(1,4,1); 
% position_TD = 1.2:1:4.2;  
% box_TD = boxplot(R_TD,'colors','r','positions',position_TD,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% hd = findobj(gca,'Tag','Box'); hd = hd(1);
% hold on  
% 
% position_TI_VTCI = 1.4:1:4.4;  
% box_TI = boxplot(R_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% hi = findobj(gca,'Tag','Box'); hi = hi(1);
% hold off   % Insert texts and labels 
% 
% hleg = legend([hd, hi], 'TD', 'TI');
% set(hleg,'FontAngle','italic','TextColor',[.3,.2,.1],...
%     'Interpreter', 'none','Location','northoutside','Orientation','horizontal',...
%     'fontSize',10);
% 
% ylabel('R') 
% 
% text('Position',[1,-0.1],'String','TS1') 
% text('Position',[2,-0.1],'String','TS2') 
% text('Position',[3,-0.1],'String','TS4')
% text('Position',[4,-0.1],'String','TS8') 
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 1]); % optimal Ns
% set(gca,'Ytick',0:0.2:1);
% set(gca,'xlim',[0.6, 5]); % optimal Ns
% axis square
% grid on
% 
% % Bias
% subplot(1,4,2); 
% position_TD = 1.2:1:4.2;  
% box_TD = boxplot(Bias_TD,'colors','r','positions',position_TD,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% hold on  
% 
% position_TI_VTCI = 1.4:1:4.4;  
% box_TI = boxplot(Bias_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% hold off   % Insert texts and labels 
% 
% ylabel(['Bias (','m^3','/','m^3',')'])
% 
% text('Position',[1,-0.58],'String','TS1') 
% text('Position',[2,-0.58],'String','TS2') 
% text('Position',[3,-0.58],'String','TS4')
% text('Position',[4,-0.58],'String','TS8') 
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[-0.5, 0.2]); % optimal Ns
% set(gca,'Ytick',-0.5:0.1:0.2);
% set(gca,'xlim',[0.6, 5]); % optimal Ns
% axis square
% grid on
% 
% % RMSE
% subplot(1,4,3); 
% position_TD = 1.2:1:4.2;  
% box_TD = boxplot(RMSE_TD,'colors','r','positions',position_TD,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% hold on  
% 
% position_TI_VTCI = 1.4:1:4.4;  
% box_TI = boxplot(RMSE_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% 
% hold off   % Insert texts and labels 
% 
% ylabel(['RMSE (','m^3','/','m^3',')'])
% 
% text('Position',[1,-0.06],'String','TS1') 
% text('Position',[2,-0.06],'String','TS2') 
% text('Position',[3,-0.06],'String','TS4')
% text('Position',[4,-0.06],'String','TS8') 
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.6]); % optimal Ns
% set(gca,'Ytick',0:0.1:0.6);
% set(gca,'xlim',[0.6, 5]); % optimal Ns
% axis square
% grid on
% 
% % ubRMSE
% subplot(1,4,4); 
% position_TD = 1.2:1:4.2;  
% box_TD = boxplot(ubRMSE_TD,'colors','r','positions',position_TD,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% hold on  
% 
% position_TI_VTCI = 1.4:1:4.4;  
% box_TI = boxplot(ubRMSE_TI_VTCI,'colors','b','positions',position_TI_VTCI,'width',0.17);  
% set(gca,'XTickLabel',{' '})  
% set(findobj(gca,'Tag','Box'),'linewidth',1)
% 
% hold off   % Insert texts and labels 
% 
% ylabel(['ubRMSE (','m^3','/','m^3',')'])
% 
% text('Position',[1,-0.03],'String','TS1') 
% text('Position',[2,-0.03],'String','TS2') 
% text('Position',[3,-0.03],'String','TS4')
% text('Position',[4,-0.03],'String','TS8') 
% 
% h=findobj(gca,'tag','Outliers');
% delete(h);
% 
% set(gca,'ylim',[0, 0.3]); % optimal Ns
% set(gca,'Ytick',0:0.05:0.3);
% set(gca,'xlim',[0.6, 5]); % optimal Ns
% axis square
% grid on
% 
% % saveas(gcf,['Results_figures/','all_matrics_TD_vs_TI_NDVI'],'tif');
% % saveas(gcf,['Results_figures/','all_matrics_TD_vs_TI_VTCI'],'tif');
% 
% clear; close all; clc
% 
% cellSizeFine = 0.01; % in degree
% cellSizeRatio =0.25/cellSizeFine;
% noCells = round(cellSizeRatio);
% 
% load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
% 
% stnIdx = [100,101,109,110];
% 
% combinedSM = NaN*ones(50,50);
% 
% combinedSM(1:25,1:25) = nanmean(Dataset_all{stnIdx(1,1), 28},3);
% combinedSM(1:25,26:50) = nanmean(Dataset_all{stnIdx(1,2), 28},3);
% combinedSM(26:50,1:25) = nanmean(Dataset_all{stnIdx(1,3), 28},3);
% combinedSM(26:50,26:50) = nanmean(Dataset_all{stnIdx(1,4), 28},3);
% 
% combinedSM = smoothn(combinedSM);
% 
% lat_stn = Dataset_all{stnIdx(1,1), 4}; lat_stn = double(lat_stn);
% row_stn = ceil(((49.5-lat_stn)/cellSizeFine));
% r_start = ceil(cellSizeRatio*floor(row_stn/cellSizeRatio));
% 
% lon_stn = Dataset_all{stnIdx(1,1), 5}; lon_stn = double(lon_stn);
% col_stn = ceil(((125+lon_stn)/cellSizeFine));
% c_start = ceil(cellSizeRatio*floor(col_stn/cellSizeRatio));
% 
% globalMap = single(NaN*ones(2525,5825));
% globalMap(r_start:r_start+noCells*2-1,c_start:c_start+noCells*2-1) = combinedSM;
% 
% lat = 24.25:0.01:49.50;
% lon = -125:0.01:-66.75;
% [lon, lat]=meshgrid(lon,lat);
% lat=flipud(lat);
% latlim=[round(lat_stn)-2 round(lat_stn)+2]; lonlim=[round(lon_stn)-2 round(lon_stn)+2]; % you can change this latlim and lonlim to define the window you want to show
% coast=load('coast');
% load worldlo
% 
% figure('units','normalized','outerposition',[0 0 1 1]);    
%     
% axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
%     'MapLonLimit',lonlim,'MLineLocation',10,...
%     'PLineLocation',10,...    
%     'MLabelParallel','south','Grid','on')
% 
% hold on
% 
% h = displaym(POline);
% set(h,'color','k')
% 
% pcolorm(lat,lon,globalMap);
% framem('FEdgeColor','black','FLineWidth',1)
% mlabel('MLabelLocation',round(lon_stn)-1:1:round(lon_stn)+1,'FontSize',8)
% plabel('PLabelLocation',round(lat_stn)-1:1:round(lat_stn)+1,'FontSize',8)
% axis off
% axis tight
% axis square
% 
% colorScheme = flipud(spring(20));
% colormap(colorScheme)
% caxis([0.40 0.75])
% cbar = colorbar;%('Ticks',0.44:0.005:0.465);
% ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])
% 
% msize = 10; lw = 2;
% plotm(double(Dataset_all{stnIdx(1,1), 4}),  double(Dataset_all{stnIdx(1,1), 5}),...
%     'r+','MarkerSize', msize,'LineWidth',lw);
% 
% plotm(double(Dataset_all{stnIdx(1,2), 4}),  double(Dataset_all{stnIdx(1,2), 5}),...
%     'r+','MarkerSize', msize,'LineWidth',lw);
% 
% plotm(double(Dataset_all{stnIdx(1,3), 4}),  double(Dataset_all{stnIdx(1,3), 5}),...
%     'r+','MarkerSize', msize,'LineWidth',lw);
% 
% plotm(double(Dataset_all{stnIdx(1,4), 4}),  double(Dataset_all{stnIdx(1,4), 5}),...
%     'r+','MarkerSize', msize,'LineWidth',lw);
