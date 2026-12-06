% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare parameters for SM disaggregation

clear; close all; clc;

fullPath = 'SM_COA_daily.mat'; % Loading coarse SM
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = 'NDVI_COA_daily.mat'; % Loading coarse VI
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

opt_decay_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
opt_k_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
LP_coarse_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
maxFit_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
for ROW = 1:size(sm_coarse,1)
    for COL = 1:size(sm_coarse,2)
        tic
        disp(['Row: ',num2str(ROW),' Col: ',num2str(COL)]);
                       
        vi_coarse_stn = vi_coarse(ROW, COL,:); vi_coarse_stn = vi_coarse_stn(:);
        sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);        
        
        [opt_decay,opt_k,LP_coarse,maxFit,~] = fun_opt_K_R2(10,vi_coarse_stn,sm_coarse_stn,0);
        
        opt_decay_all(ROW,COL) = opt_decay;
        opt_k_all(ROW,COL) = opt_k;
        LP_coarse_all(ROW,COL) = LP_coarse;
        maxFit_all(ROW,COL) = maxFit;
        
        toc        
    end
end

save_filename = 'opt_decay_all.mat';
save(save_filename,'opt_decay_all','-v7.3');

save_filename = 'opt_k_all.mat';
save(save_filename,'opt_k_all','-v7.3');

save_filename = 'LP_coarse_all.mat';
save(save_filename,'LP_coarse_all','-v7.3');

save_filename = 'maxFit_all.mat';
save(save_filename,'maxFit_all','-v7.3');