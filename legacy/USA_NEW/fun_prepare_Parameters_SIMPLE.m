function fun_prepare_Parameters_SIMPLE(stnIdx, scc,allInform,sm_coarse,inputVI,outputFolder)
tic

ROW = scc(stnIdx,1);
COL = scc(stnIdx,2);

name_stn = allInform{ROW == cell2mat(allInform(:,7)) &...
    COL == cell2mat(allInform(:,8)),2};

disp(['ROW_',num2str(ROW),'_COL_',num2str(COL), ' / ',name_stn, ' / in progress']);

sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);
load([inputVI,'\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']);
vi_coarse_stn = vi_daily; vi_daily; vi_coarse_stn = vi_coarse_stn(:);

% [opt_decay,opt_k,LP_coarse,maxFit,~] = fun_opt_K_R2(10,vi_coarse_stn,sm_coarse_stn,0);
[opt_decay,opt_k,LP_coarse,maxFit,InterC,~] =...
    fun_opt_K_R2_1_SIMPLE(vi_coarse_stn,sm_coarse_stn);

para_all.alpha = opt_decay;
para_all.wsize = opt_k;
para_all.L = LP_coarse;
para_all.maxFit = maxFit;
para_all.InterC = InterC;

save_filename = [outputFolder,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
save(save_filename,'para_all','-v7.3');

elsTime = toc;
disp(['ROW_',num2str(ROW),'_COL_',num2str(COL), ' / ',...
    name_stn,' elsTime = ', num2str(round(elsTime,2)), ' sec']);

end