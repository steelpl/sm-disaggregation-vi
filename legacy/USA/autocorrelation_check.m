clear all; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const60_1.mat')
load('LPRM_raw.mat')
load('NDVI_COA_smoothn_daily.mat')
% load('VTCI_NDVI_GRID_COA_simplest.mat')

STEP = 1;

lags = [];
for i = 1:size(Dataset_all,1)
    
    name_stn = Dataset_all{i, 3};
    
    Row_stn = Dataset_all{i, 1};
    Col_stn = Dataset_all{i, 2};
    
    SM_coarse = sm(Row_stn,Col_stn,:); SM_coarse = SM_coarse(:);    
    NDVI_coarse = ndvi(Row_stn,Col_stn,:); NDVI_coarse = NDVI_coarse(:);    
    
    [acor,lag] = xcorr(SM_coarse,NDVI_coarse);
    [~,I] = max(abs(acor));
    lagDiff = lag(I)
    lags = [lags;lagDiff];
    
%     if STEP > 1
%         temp0 = [];
%         for j = 1:STEP-1:size(SM_coarse,1)-(STEP-1)
%             tempdata0 = SM_coarse(j:j+(STEP-1),1);
%             temp0 = [temp0;nanmean(tempdata0)];
%             
%         end
%         
%         SM_coarse = temp0;
%     end
%     
%     subplot(1,2,1)
%     autocorr(SM_coarse,round(200/STEP));   
%     title(['ACF_',name_stn],'interpreter','none');      
%     ylim([-0.5 1]);
%     axis square
%     
% %     ACF = autocorr(SM_coarse,100);  
%     
%     subplot(1,2,2)
%     parcorr(SM_coarse,round(200/STEP));   
%     title(['PACF_',name_stn],'interpreter','none');        
%     ylim([-0.5 1]);
%     axis square
%     
% %     PACF = parcorr(SM_coarse,100);   
%     
% %     saveas(gcf,['ACF/',num2str(i),'_',name_stn],'tif');   
    
    
end

% x = SM_coarse(1:end-4,1);
% y = SM_coarse(3:end-2,1);
% z = SM_coarse(5:end,1);
% 
% partialcorr(x,y,z)

partialcorr
