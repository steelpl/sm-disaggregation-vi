clear all; close all; clc

load('Results_MED_LPRM_NDVI_MEM_const60_1.mat')
load('LPRM_raw.mat'); sm = sm/100;
% load('NDVI_COA_smoothn_daily.mat')
load('VTCI_NDVI_GRID_COA_simplest.mat')

k = 60;

lags = [];
for i = 1:size(Dataset_all,1)
    
    name_stn = Dataset_all{i, 3};
    
    Row_stn = Dataset_all{i, 1};
    Col_stn = Dataset_all{i, 2};
    
    SM_coarse = sm(Row_stn,Col_stn,:); SM_coarse = SM_coarse(:);    
    VI_coarse = vtci(Row_stn,Col_stn,:); VI_coarse = VI_coarse(:);   
    
    
    
    SSE_all = [];
    for w = 0:0.1:1        
        SM_hat_all = SM_coarse;
        Err_all = [];
        for j = 1:size(SM_coarse,1)
            
            if j == 1
                SM_hat = SM_coarse(j,1);
                
            else                
                SM_hat = nansum([w*SM_hat_all(j-1,1);(1-w)*SM_coarse(j,1)]);
                
            end
            
            
            Err = (SM_hat-SM_coarse(j,1))^2;
            Err_all = [Err_all;Err];
            
            SM_hat_all(j,1) = SM_hat;
            
        end        
        SM_hat_all(isnan(SM_coarse)) = NaN;
        
        plot(SM_coarse);
        hold on
        plot(SM_hat_all);
        hold off
        
        SSE = nansum(Err_all);
        
        SSE_all = [SSE_all;w,SSE];
        
    end
    
end


