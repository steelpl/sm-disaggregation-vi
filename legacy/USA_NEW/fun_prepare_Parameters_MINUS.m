function fun_prepare_Parameters_MINUS(stnIdx, scc,allInform,sm_coarse,inputVI,outputFolder,Dataset_all)
tic

ROW = scc(stnIdx,1);
COL = scc(stnIdx,2);

load(['NDVI_PARA\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']);
oldFit = para_all.maxFit;

clear para_all

name_stn = allInform{ROW == cell2mat(allInform(:,7)) &...
    COL == cell2mat(allInform(:,8)),2};

% Initial_alpha = Dataset_all{ROW == cell2mat(Dataset_all(:,1)) &...
%     COL == cell2mat(Dataset_all(:,2)),19};
% Initial_k = Dataset_all{ROW == cell2mat(Dataset_all(:,1)) &...
%     COL == cell2mat(Dataset_all(:,2)),20};
% Initial_L = Dataset_all{ROW == cell2mat(Dataset_all(:,1)) &...
%     COL == cell2mat(Dataset_all(:,2)),22};
% Initial_I = Dataset_all{ROW == cell2mat(Dataset_all(:,1)) &...
%     COL == cell2mat(Dataset_all(:,2)),36};
% 
% Initial_alpha = round(Initial_alpha*1000);
% Initial_all = [Initial_alpha Initial_k Initial_L Initial_I];

disp(['ROW_',num2str(ROW),'_COL_',num2str(COL), ' / ',name_stn, ' / in progress']);

sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);
load([inputVI,'\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']);
vi_coarse_stn = vi_daily; vi_daily; vi_coarse_stn = vi_coarse_stn(:);

% [opt_decay,opt_k,LP_coarse,maxFit,~] = fun_opt_K_R2(10,vi_coarse_stn,sm_coarse_stn,0);
[opt_decay,opt_k,LP_coarse,maxFit,InterC,~] =...
    fun_opt_K_R2_1_MINUS(vi_coarse_stn,sm_coarse_stn);%,Initial_all);

if maxFit > oldFit
    para_all.alpha = opt_decay;
    para_all.wsize = opt_k;
    para_all.L = LP_coarse;
    para_all.maxFit = maxFit;
    para_all.InterC = InterC;
    
    save_filename = [outputFolder,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
    save(save_filename,'para_all','-v7.3');
    
end

elsTime = toc;
disp(['ROW_',num2str(ROW),'_COL_',num2str(COL), ' / ',...
    name_stn,' elsTime = ', num2str(round(elsTime,2)), ' sec']);

end