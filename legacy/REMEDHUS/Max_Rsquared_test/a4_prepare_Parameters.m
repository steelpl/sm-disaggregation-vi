% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare parameters for SM disaggregation

clear; close all; clc;

parpool('local', 20);

% date_list = FUN_GenDateList(2009, 2011);
% startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
% endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries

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
I_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
% order_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
% m_all = single(NaN(size(sm_coarse,1),size(sm_coarse,2)));
for ROW = 1:size(sm_coarse,1)
    for COL = 1:size(sm_coarse,2)
        tic
        disp(['Row: ',num2str(ROW),' Col: ',num2str(COL)]);
                       
        vi_coarse_stn = vi_coarse(ROW, COL,:); vi_coarse_stn = vi_coarse_stn(:);
        sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);        
        
        [opt_decay,opt_k,LP_coarse,maxFit,InterC,~] =...
            fun_opt_K_R2_1(vi_coarse_stn,sm_coarse_stn);
        
%         [opt_decay,opt_k,LP_coarse,maxFit,InterC,Order,M,~] =...
%             fun_opt_K_R2_1(vi_coarse_stn,sm_coarse_stn);
        
        opt_decay_all(ROW,COL) = opt_decay;
        opt_k_all(ROW,COL) = opt_k;
        LP_coarse_all(ROW,COL) = LP_coarse;
        maxFit_all(ROW,COL) = maxFit;
        I_all(ROW,COL) = InterC;
%         order_all(ROW,COL) = Order;
%         m_all(ROW,COL) = M;
        
        disp(['alpah: ',num2str(opt_decay,2)]);
        disp(['w_size: ',num2str(opt_k)]);
        
        disp(['Slope: ',num2str(LP_coarse,2)]);
        disp(['Intercept: ',num2str(InterC,2)]);
        
%         disp(['Order: ',num2str(Order)]);
%         disp(['M: ',num2str(M)]);
        
        disp(['Fitness: ',num2str(maxFit,2)]);        
        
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

save_filename = 'I_all.mat';
save(save_filename,'I_all','-v7.3');

% save_filename = 'order_all.mat';
% save(save_filename,'order_all','-v7.3');
% 
% save_filename = 'm_all.mat';
% save(save_filename,'m_all','-v7.3');