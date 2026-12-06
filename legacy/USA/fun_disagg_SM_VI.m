function fun_disagg_SM_VI(STEP,RES,SM, VI,DMTH,KTYP,...
    indices,all_stn_inform, outputFolder,min_obs, startDate_pro,endDate_pro)

warning('off','all')

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);

% Initial setting
cellSizeCoarse = 0.25; % in degree

if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
    cellSizeFine = 0.002604344781574; % in degree
    
elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
    cellSizeFine = 0.01; % in degree
    
end

cellSizeRatio =cellSizeCoarse/cellSizeFine;
noCells = round(cellSizeRatio);

p = noCells^2;

date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);
start_IDX = find(startDate_pro == date_list_selected(:,1));

data_datenum =[];
for i = 1:size(date_list_selected,1)
    
    DateString = [num2str(date_list_selected(i,1)), '013000']; % Descending
    tempDN = datenum(DateString,'yyyymmddHHMMSS');
    data_datenum =[data_datenum;tempDN];
    
end

temp = [];
for i = 1:STEP:size(date_list_selected,1)
    
    tempDateNum = data_datenum(i:i+STEP-1,1);
    temp = [temp;nanmean(tempDateNum)];
    
end

data_datenum = temp;

startDN = datenum([num2str(startDate_pro), '013000'],'yyyymmddHHMMSS');
temp_abs = abs(startDN - data_datenum);
[~, startDate_pro_idx] = min(temp_abs); %index of closest value

endDN = datenum([num2str(endDate_pro), '013000'],'yyyymmddHHMMSS');
temp_abs = abs(endDN - data_datenum);
[~, endDate_pro_idx] = min(temp_abs); %index of closest value
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

% Load data of sub-stations
no_substns = length(indices);
empty_substn = [];
for sub_stn=1:no_substns
    
    stnidx = indices(sub_stn,1);
    stn_name = all_stn_inform{stnidx,1};
    
    eval(['sm_Fullfilename =''','INSU_SM/', stn_name,'.mat',''';']);
    load(sm_Fullfilename);
    sm_insitu_pt = VAR.SOILM;
    sm_insitu_pt = [NaN*ones(start_IDX-1,1);sm_insitu_pt];
    
    temp0 = [];
    for i = 1:STEP:size(date_list_selected,1)
        tempdata0 = sm_insitu_pt(i:i+STEP-1,1);
        temp0 = [temp0;nanmean(tempdata0)];
        
    end
    
    sm_insitu_pt = temp0;
    
    stn_lat = all_stn_inform{stnidx,2};
    ROW_stn = all_stn_inform{stnidx,6};
    row_stn = all_stn_inform{stnidx,8};
    rowStart_region= all_stn_inform{stnidx,10};
    i_stn= all_stn_inform{stnidx,12};
        
    stn_lon = all_stn_inform{stnidx,3};
    COL_stn = all_stn_inform{stnidx,7};
    col_stn = all_stn_inform{stnidx,9};
    colStart_region= all_stn_inform{stnidx,11};
    j_stn= all_stn_inform{stnidx,13};    
        
    filePath = [VI,'_',RES,'_smoothn_daily/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
    file_exist_input = exist(filePath, 'file');
    
    filePath = [outputFolder,'/', 'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
    file_exist_output = exist(filePath, 'file');
    
    tc_stn = tc(ROW_stn, COL_stn);
    wf_stn = wf(ROW_stn, COL_stn);
    coastline_map_stn = coastline_map(ROW_stn, COL_stn);
    
    if file_exist_input == 0 || file_exist_output == 2 ||...
            tc_stn >=10 || wf_stn >= 10 || coastline_map_stn ~= 1
        return
    end    
    
    stn_ele = all_stn_inform{stnidx,4};
    stn_dth = all_stn_inform{stnidx,5};
        
    % Combine loaded data
    stn_inform(sub_stn, 1:13) = [{stn_name},... % 1
        stn_lat, stn_lon, ROW_stn,COL_stn,row_stn,col_stn,... % 2 - 7
        rowStart_region,colStart_region,i_stn,j_stn,stn_ele, stn_dth]; % 8 - 13    
    
    stn_clay = all_stn_inform{stnidx,14};
    stn_sand = all_stn_inform{stnidx,15};
    stn_silt = all_stn_inform{stnidx,16};
    
    stn_inform(sub_stn, 21:23) = {stn_clay,stn_sand,stn_silt};
    
    load(['Results_datasets\K_',SM,'_',VI,KTYP,'.mat'])
    k = K(ROW_stn,COL_stn);    
%     k = round(k/STEP);
    
    nr_non_nans = sum(~isnan(VAR.SOILM(:,1)));    
    if nr_non_nans >= min_obs % && isnan(RatK) ~= 1
        
        % RS SM - coarse
        fullPath = [SM, '_raw.mat'];        
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
        if strcmp(SM,'LPRM') == 1
            sm_coarse = sm_coarse/100;
        end
        sm_coarse_stn = sm_coarse(ROW_stn,COL_stn,:); sm_coarse_stn = sm_coarse_stn(:);
        
        % MODIS VI - coarse       
        fullPath = [VI,'_COA_smoothn_daily.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
        vi_coarse_stn = vi_coarse(ROW_stn,COL_stn,:); vi_coarse_stn=vi_coarse_stn(:);       
        
        temp1 = []; temp2 = []; 
        for i = 1:STEP:size(date_list_selected,1)
            tempdata1 = sm_coarse_stn(i:i+STEP-1,1);
            temp1 = [temp1;nanmean(tempdata1)];
            
            tempdata2 = vi_coarse_stn(i:i+STEP-1,1);
            temp2 = [temp2;nanmean(tempdata2)];            
            
        end
        
        sm_coarse_stn = temp1;
        vi_coarse_stn = temp2;
        
        % LP calculation
        x = vi_coarse_stn;
        y = sm_coarse_stn;
        [opt_decay,opt_k,LP_coarse,maxFit,~] = fun_opt_K(k,x,y,1);
        
        k = opt_k;
        
%         scatter(x,avgd_y);
        
        stn_inform{sub_stn, 14} = maxFit;
        
%         R_SM_VI = corrcoef(x,y,'rows','pairwise'); R_SM_VI = R_SM_VI(2,1);
%         stn_inform{sub_stn, 14} = R_SM_VI;
        
        % MODIS VI - fine       
        fullPath = [VI,'_',RES,'_smoothn_daily/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);
        
        kk = 1;
        temp3 = NaN(noCells, noCells, size(vi_coarse_stn,1));
        for i = 1:STEP:size(date_list_selected,1)
                       
            tempdata3 = vi_fine(:,:,i:i+STEP-1);
            temp3(:,:,kk) = nanmean(tempdata3,3);            
            
            kk = kk +1;
            
        end
        vi_fine = temp3;        
        
        theIdx = [];
        if sub_stn > 1
            
            rowAll = cell2mat(stn_inform(1:sub_stn-1, 6));
            colAll = cell2mat(stn_inform(1:sub_stn-1, 7));
            theIdx = find(row_stn == rowAll & col_stn == colAll);
            if isempty(theIdx) ~= 1; theIdx = theIdx(1,1); end
            
        end
        
        if isempty(theIdx) == 1
            t = 1;
            sm_fine = single(NaN(noCells,noCells,noSteps+k));
            for com_date = startDate_pro_idx-k:endDate_pro_idx
                tic
                tempvi = vi_fine(:,:,com_date);
                noObs = sum(~isnan(tempvi(:)));
                tempvi = (noObs*vi_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;                
                
                if strcmp(DMTH,'_PRO') == 1 % Time-independent appraoch
                                        
                    noObs = sum(~isnan(tempvi(:)));
                    sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
                    
                else % Time-dependent appraoch
                    
                    if t <= k && isnan(sm_coarse_stn(com_date,1)) ~= 1 % for warming-up period
                                                
                        noObs = sum(~isnan(tempvi(:)));
                        sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
                        
                    elseif t > k  && isnan(sm_coarse_stn(com_date,1)) ~= 1 % after warming-up period
                        
                        tempSM_coarse = sm_coarse_stn(com_date-k+1:com_date,1);
                        [~,~,ci,~] = ttest(tempSM_coarse(:));
                        interval_coarse = (ci(2)-ci(1))/2;
                        
%                         firstSM_coarse = sm_coarse_stn(com_date-k,1);
                        
                        if interval_coarse > 0.2 ||  isnan(LP_coarse) == 1 || ...
                                isnan(opt_decay) == 1 || isnan(opt_k) == 1 % || ...
                                %isnan(firstSM_coarse) == 1
                            
                            noObs = sum(~isnan(tempvi(:)));
                            temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;           
                            
                        else            

                            temp_sm_fine_vi = single(sm_coarse_stn(com_date,1)*ones(noCells,noCells));
%                             noObs = sum(~isnan(tempvi(:)));
%                             temp_sm_fine_vi = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
                            
                            temp_sm_fine = single(NaN(noCells,noCells)); 
                            for row = 1:noCells
                                for col = 1:noCells
                                    
                                    % Previous time step i = t-k+1-d : t-d
                                    first_SM = NaN;
                                    d = 0;
                                    while isnan(first_SM) == 1
                                        d = d+1;
                                        
                                        if t-k+1-d < 1 || d > 1
                                            break
                                        end
                                        
                                        first_SM = sm_fine(row,col, t-k+1-d);
                                        
                                    end
                                    
                                    if t-k+1-d < 1 || d > 1
                                        d = 1;
                                    end
                                    
                                    % Previous time step i = t-k+1-d : t-d                                    
                                    tempSM_fine1 = sm_fine(row,col, t-k+1-d : t-d); tempSM_fine1 = tempSM_fine1(:);                                    
                                    weight_1 = [];
                                    for j = 1:size(tempSM_fine1,1)
                                        weight_1 = [weight_1;opt_decay^(size(tempSM_fine1, 1) - j)];                                        
                                    end
                                    
                                    data_all1 = [weight_1.*tempSM_fine1,weight_1]; % weighted SM, weight
                                    [any_nan_rows, ~] = find(isnan(data_all1));
                                    data_all1(any_nan_rows,:) = [];                                    
                                    avg_tempSM_fine1 =sum(data_all1(:,1))/sum(data_all1(:,2));
                                    
                                    % Present time step i = t-k+1 : t
                                    tempSM_fine2 = sm_fine(row,col, t-k+1:t); tempSM_fine2 = tempSM_fine2(:);
                                    weight_2 = [];
                                    for j = 1:size(tempSM_fine2,1)
                                        weight_2 = [weight_2;opt_decay^(size(tempSM_fine2, 1) - j)];                                        
                                    end
                                    
                                    data_all2 = [weight_2.*tempSM_fine2,weight_2]; % weighted SM, weight
                                    [any_nan_rows, ~] = find(isnan(data_all2));
                                    data_all2(any_nan_rows,:) = [];             
                                    sum_weight = sum(data_all2(:,2)) + 1;
                                    sum_weiSM = sum(data_all2(:,1));
                                    
                                    % delta vegetation                                    
                                    delta_VI = vi_fine(row,col, t) - vi_fine(row,col, t-d);
                                    
                                    if avg_tempSM_fine1 >= 0 &&...
                                            isnan(tempSM_fine1(1)) ~= 1 &&...
                                             sum_weight > 1 && sum_weiSM > 0
                                        
                                        temp_sm_fine(row,col) =...
                                            sum_weight*(LP_coarse*delta_VI+avg_tempSM_fine1) - sum_weiSM;
                                        
                                    end
                                    
                                end
                            end
                            
                            % Bias correction
                            diff_meanSM = 9999;
                            count = 0;
                            while diff_meanSM > 0.0001
                                a2 = - 9999;
                                while a2 < 0 || a2 > 0.99
                                    temp_sm_fine = (temp_sm_fine -  nanmean(temp_sm_fine(:))) +...
                                        sm_coarse_stn(com_date,1);
                                    temp_sm_fine(temp_sm_fine < 0 | temp_sm_fine > 0.99) = NaN;
                                    
%                                     try
%                                         temp_sm_fine=knnimpute(temp_sm_fine);
%                                     catch
%                                     end
                                    
                                    a1 = nanmean(temp_sm_fine(:)); b1 = sum(~isnan(temp_sm_fine(:)));
                                    a2 =  ((sm_coarse_stn(com_date,1)*p)-a1*b1)/(p-b1);
                                    
                                    if isnan(a2) == 1 || isinf(a2) == 1
                                        break
                                        
                                    elseif  a2 >=0 && a2<= 0.99
                                        break
                                        
                                    end
                                    
                                    if a2 < 0
                                        temp_sm_fine = temp_sm_fine - 0.001;
                                        
                                    elseif a2 > 0.99
                                        temp_sm_fine = temp_sm_fine + 0.001;
                                        
                                    end
                                    
                                end
                                
                                if isnan(a2) ~= 1 && isinf(a2) ~= 1 && a2 >=0 && a2 <= 0.99
                                    
                                    temp_sm_fine_vi(~isnan(temp_sm_fine)) = NaN;
                                    temp_sm_fine_vi = (temp_sm_fine_vi -  nanmean(temp_sm_fine_vi(:))) + a2;
                                    
                                end
                                                               
                                temp_sm_fine(isnan(temp_sm_fine)) = temp_sm_fine_vi(isnan(temp_sm_fine));
                                
                                diff_meanSM = ...
                                    abs(nanmean(temp_sm_fine(:)) - sm_coarse_stn(com_date,1));
                                
                                count = count +1;
                                
                                if count > 100
                                    break
                                end
                                
                            end
                            
                        end
                        
                        sm_fine(:,:,t) = temp_sm_fine;                        
                    end
                end
                t = t + 1;
                toc
            end         

            
            if sub_stn == 1
                data_datenum(1:startDate_pro_idx-1,:)= [];
            end
            sm_insitu_pt(1:startDate_pro_idx-1,:)= [];
            sm_coarse_pt = sm_coarse_stn(:); sm_coarse_pt(1:startDate_pro_idx-1,:)= [];
            sm_fine_pt = sm_fine(i_stn,j_stn,:); sm_fine_pt = sm_fine_pt(:); sm_fine_pt(1:k,:)=[];
            sm_fine_all = sm_fine; sm_fine_all(:,:,1:k)=[];
                     
            [Rc, ~] = corrcoef(sm_insitu_pt, sm_coarse_pt, 'rows', 'pairwise'); Rc=Rc(2,1);
            [Rf, ~] = corrcoef(sm_insitu_pt, sm_fine_pt, 'rows', 'pairwise'); Rf=Rf(2,1);
            
            stn_inform{sub_stn, 15} = Rc;
            stn_inform{sub_stn, 16} = Rf;
            stn_inform{sub_stn, 17} = k;            
            
            tempDataset = [data_datenum,... % 1
                sm_insitu_pt,sm_coarse_pt,sm_fine_pt]; % 2,3,4            
            
            stn_inform{sub_stn, 18} = tempDataset;
            stn_inform{sub_stn, 19} = sm_fine_all;                        
            stn_inform{sub_stn, 20} = opt_decay;                        
            
            if isnan(Rf) == 1
                empty_substn = [empty_substn;sub_stn];
            end                
            
        elseif isempty(theIdx) ~= 1
            sm_insitu_pt(1:startDate_pro_idx-1,:)= [];
            
            tempDataset = stn_inform{theIdx, 18};
            
            sm_coarse_pt = tempDataset(:,3);
            sm_fine_pt = tempDataset(:,4);
            sm_fine_all = stn_inform{theIdx, 19};
            
            [Rc, ~] = corrcoef(sm_insitu_pt, sm_coarse_pt, 'rows', 'pairwise'); Rc=Rc(2,1);
            [Rf, ~] = corrcoef(sm_insitu_pt, sm_fine_pt, 'rows', 'pairwise'); Rf=Rf(2,1);
            
            stn_inform{sub_stn, 15} = Rc;
            stn_inform{sub_stn, 16} = Rf;
            stn_inform{sub_stn, 17} = k;            
            
            tempDataset = [data_datenum,... % 1
                sm_insitu_pt,sm_coarse_pt,sm_fine_pt]; % 2,3,4            
            
            stn_inform{sub_stn, 18} = tempDataset;
            stn_inform{sub_stn, 19} = sm_fine_all;
            stn_inform{sub_stn, 20} = opt_decay;                                    
            
            if isnan(Rf) == 1
                empty_substn = [empty_substn;sub_stn];
            end
            
        end        
        
    else
        empty_substn = [empty_substn;sub_stn];
        
    end
    
end

if isempty(empty_substn) ~= 1; stn_inform(empty_substn,:) = []; end

DataSet = stn_inform;

% Save results
if isempty(DataSet) == 0    
    save_filename = [outputFolder,'/',...
        'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
    save(save_filename,'DataSet','-v7.3');    
end

end % End of function

% function fun_disagg_SM_VI(STEP,RES,SM, VI,DMTH,KTYP,...
%     indices,all_stn_inform, outputFolder,min_obs, startDate_pro,endDate_pro)
% 
% warning('off','all')
% 
% % thR = 0;
% 
% % relativeRng = 0.4;
% % adhoc_max = 1;
% % dof = relativeRng*adhoc_max;
% % adhoc_min = adhoc_max - dof;
% 
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);
% load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
% 
% % Initial setting
% cellSizeCoarse = 0.25; % in degree
% 
% if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
%     cellSizeFine = 0.002604344781574; % in degree
% elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
%     cellSizeFine = 0.01; % in degree
% end
% 
% cellSizeRatio =cellSizeCoarse/cellSizeFine;
% noCells = round(cellSizeRatio);
% % p = noCells^2;
% 
% date_list = FUN_GenDateList(2010, 2020);
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% start_IDX = find(startDate_pro == date_list_selected(:,1));
% 
% data_datenum =[];
% for i = 1:size(date_list_selected,1)
%     
%     DateString = [num2str(date_list_selected(i,1)), '013000']; % Descending
%     tempDN = datenum(DateString,'yyyymmddHHMMSS');
%     data_datenum =[data_datenum;tempDN];
%     
% end
% 
% temp = [];
% for i = 1:STEP:size(date_list_selected,1)
%     
%     tempDateNum = data_datenum(i:i+STEP-1,1);
%     temp = [temp;nanmean(tempDateNum)];
%     
% end
% 
% data_datenum = temp;
% 
% startDN = datenum([num2str(startDate_pro), '013000'],'yyyymmddHHMMSS');
% temp_abs = abs(startDN - data_datenum);
% [~, startDate_pro_idx] = min(temp_abs); %index of closest value
% 
% endDN = datenum([num2str(endDate_pro), '013000'],'yyyymmddHHMMSS');
% temp_abs = abs(endDN - data_datenum);
% [~, endDate_pro_idx] = min(temp_abs); %index of closest value
% noSteps = endDate_pro_idx - startDate_pro_idx + 1;
% 
% % Load data of sub-stations
% no_substns = length(indices);
% empty_substn = [];
% for sub_stn=1:no_substns
%     
%     stnidx = indices(sub_stn,1);
%     stn_name = all_stn_inform{stnidx,1};
%     
%     eval(['sm_Fullfilename =''','INSU_SM/', stn_name,'.mat',''';']);
%     load(sm_Fullfilename);
%     sm_insitu_pt = VAR.SOILM;
%     sm_insitu_pt = [NaN*ones(start_IDX-1,1);sm_insitu_pt];
%     
%     temp0 = [];
%     for i = 1:STEP:size(date_list_selected,1)
%         tempdata0 = sm_insitu_pt(i:i+STEP-1,1);
%         temp0 = [temp0;nanmean(tempdata0)];
%         
%     end
%     
%     sm_insitu_pt = temp0;
%     
%     stn_lat = all_stn_inform{stnidx,2};
%     ROW_stn = all_stn_inform{stnidx,6};
%     row_stn = all_stn_inform{stnidx,8};
%     rowStart_region= all_stn_inform{stnidx,10};
%     i_stn= all_stn_inform{stnidx,12};
%         
%     stn_lon = all_stn_inform{stnidx,3};
%     COL_stn = all_stn_inform{stnidx,7};
%     col_stn = all_stn_inform{stnidx,9};
%     colStart_region= all_stn_inform{stnidx,11};
%     j_stn= all_stn_inform{stnidx,13};    
%         
%     filePath = [VI,'_',RES,'_smoothn_daily/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
%     file_exist_input = exist(filePath, 'file');
%     
%     filePath = [outputFolder,'/', 'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
%     file_exist_output = exist(filePath, 'file');
%     
%     tc_stn = tc(ROW_stn, COL_stn);
%     wf_stn = wf(ROW_stn, COL_stn);
%     coastline_map_stn = coastline_map(ROW_stn, COL_stn);
%     
%     if file_exist_input == 0 || file_exist_output == 2 ||...
%             tc_stn >=10 || wf_stn >= 10 || coastline_map_stn ~= 1
%         return
%     end    
%     
%     stn_ele = all_stn_inform{stnidx,4};
%     stn_dth = all_stn_inform{stnidx,5};
%     
%     % Combine loaded data
%     stn_inform(sub_stn, 1:13) = [{stn_name},... % 1
%         stn_lat, stn_lon, ROW_stn,COL_stn,row_stn,col_stn,... % 2 - 7
%         rowStart_region,colStart_region,i_stn,j_stn,stn_ele, stn_dth];  % 8 - 13    
%         
% %     fullPath = ['Results_datasets\R_',SM,'_',VI,'.mat']; % Loading Rs with windows
% %     load(fullPath);  var_name = whos('-file',fullPath);
% %     var_name = var_name.name; eval(['R = ',var_name,';']); eval(['clear ',var_name,';']);
% %     R_stn = R(ROW_stn,COL_stn,:); R_stn = R_stn(:); 
% %     R_stn = smooth(R_stn,0.2,'rloess');
%     
%     load(['Results_datasets\K_',SM,'_',VI,KTYP,'.mat'])
%     k = K(ROW_stn,COL_stn);    
%     k = round(k/STEP);
%     
%     nr_non_nans = sum(~isnan(VAR.SOILM(:,1)));    
%     if nr_non_nans >= min_obs % && isnan(RatK) ~= 1
%         % RS SM - coarse
%         fullPath = [SM, '_raw.mat'];        
%         load(fullPath); var_name = whos('-file',fullPath);
%         var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
%         sm_coarse_stn = sm_coarse(ROW_stn,COL_stn,:); sm_coarse_stn = sm_coarse_stn(:);
%         if strcmp(SM,'LPRM') == 1
%             sm_coarse_stn = sm_coarse_stn/100;
%         end
%         
%         % MODIS VI - coarse       
%         fullPath = [VI,'_COA_smoothn_daily.mat'];
%         load(fullPath); var_name = whos('-file',fullPath);
%         var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
%         vi_coarse_stn = vi_coarse(ROW_stn,COL_stn,:); vi_coarse_stn=vi_coarse_stn(:);       
%         
%         temp1 = []; temp2 = []; 
%         for i = 1:STEP:size(date_list_selected,1)
%             tempdata1 = sm_coarse_stn(i:i+STEP-1,1);
%             temp1 = [temp1;nanmean(tempdata1)];
%             
%             tempdata2 = vi_coarse_stn(i:i+STEP-1,1);
%             temp2 = [temp2;nanmean(tempdata2)];            
%             
%         end
%         
%         sm_coarse_stn = temp1;
%         vi_coarse_stn = temp2;
%         
%         % LP calculation
%         x = vi_coarse_stn;
%         y = sm_coarse_stn;        
%         y = m_avg(y,k);
%         mdl = fitlm(x,y,'Intercept',false);
% %         LP_coarse = round(table2array(mdl.Coefficients(1,1)),2); % Slope
%         Rsquared  = mdl.Rsquared.Ordinary;
%         
%         RsquaredatK = Rsquared;
%         stn_inform{sub_stn, 14} = RsquaredatK;
%         
%         % MODIS VI - fine       
%         fullPath = [VI,'_',RES,'_smoothn_daily/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
%         load(fullPath); var_name = whos('-file',fullPath);
%         var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);
%         
%         kk = 1;
%         temp3 = NaN*ones(noCells, noCells, size(vi_coarse_stn,1));
%         for i = 1:STEP:size(date_list_selected,1)
%                        
%             tempdata3 = vi_fine(:,:,i:i+STEP-1);
%             temp3(:,:,kk) = nanmean(tempdata3,3);            
%             
%             kk = kk +1;
%             
%         end
%         vi_fine = temp3;
%         
%         % 'LP' Loading linear parameter
%         %         fullPath =['Results_datasets\LP_',SM,'_',VI,KTYP,'.mat'];
%         %         load(fullPath); var_name = whos('-file',fullPath);
%         %         var_name = var_name.name; eval(['linear_para = ',var_name,';']); eval(['clear ',var_name,';']);
%         %         LP_stn = linear_para(ROW_stn,COL_stn,:);
%         %         LP_stn=LP_stn(:);
%         %         LP_stn=nanmean(LP_stn(:));
%         
%         theIdx = [];
%         if sub_stn > 1
%             
%             rowAll = cell2mat(stn_inform(1:sub_stn-1, 6));
%             colAll = cell2mat(stn_inform(1:sub_stn-1, 7));
%             theIdx = find(row_stn == rowAll & col_stn == colAll);
%             if isempty(theIdx) ~= 1; theIdx = theIdx(1,1); end
%             
%         end
%         
%         if isempty(theIdx) == 1
%             t = 1;
%             sm_fine = single(NaN*ones(noCells,noCells,noSteps+k));
%             for com_date = startDate_pro_idx-k:endDate_pro_idx
%                 tic
%                 tempvi = vi_fine(:,:,com_date);
%                 noObs = sum(~isnan(tempvi(:)));
%                 tempvi = (noObs*vi_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;                
%                 
%                 if strcmp(DMTH,'_PRO') == 1 % Time-independent appraoch
%                                         
%                     noObs = sum(~isnan(tempvi(:)));
%                     sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
%                     
%                 else % Time-dependent appraoch
%                     
%                     if t <= k && isnan(sm_coarse_stn(com_date,1)) ~= 1 % for warming-up period
%                         
%                         noObs = sum(~isnan(tempvi(:)));
%                         sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;
%                         
%                     elseif t > k  && isnan(sm_coarse_stn(com_date,1)) ~= 1 % after warming-up period
%                         
%                         tempSM_coarse = sm_coarse_stn(com_date-k+1:com_date,1);
%                         tempVI_coarse = vi_coarse_stn(com_date-k+1:com_date,1);
%                         %                         [~,~,ci,~] = ttest(tempSM_coarse(:));
%                         %                         interval_coarse = (ci(2)-ci(1))/2;
%                         %                         tempVI_coarse = double(vi_coarse_stn(com_date,1));
%                         max_SM = max(tempSM_coarse(:)); min_SM = min(tempSM_coarse(:));
%                         %                         mean_SM = nanmean(tempSM_coarse(:)); std_SM = nanstd(tempSM_coarse(:));                        
%                         [R_coarse, ~] = corrcoef(tempSM_coarse, tempVI_coarse,'rows','pairwise');
%                         R_coarse = R_coarse(2,1); % p_coarse = p_coarse(2,1);
%                         
% %                         recent_sm = sm_fine(:,:,t-k+1:t-1);
% %                         recent_sm = nanmean(recent_sm,3); %recent_sm = recent_sm(:);
%                         %                             max_recent_sm = max(recent_sm(:)); min_recent_sm = min(recent_sm(:));
% %                         mean_recent_sm = nanmean(recent_sm(:)); std_recent_sm = nanstd(recent_sm(:));
%                         
% %                         disp(['Mean : ',num2str(mean_recent_sm),'_Std : ',num2str(std_recent_sm)]);
%                         
%                         if isnan(max_SM) == 1 || isnan(min_SM) == 1|| isnan(R_coarse) == 1 % ||...
% %                             interval_coarse > 0.2  ||  RsquaredatK < thR  %|| isnan(RatK) == 1
%                             
%                             noObs = sum(~isnan(tempvi(:)));
%                             temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;           
%                             
%                         else
%                             
% %                             noObs = sum(~isnan(tempvi(:)));
% %                             temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvi(:))).*tempvi;   
% 
%                             temp_sm_fine =  single(NaN*ones(noCells,noCells)); 
%                             for row = 1:noCells
%                                 for col = 1:noCells       
%                                     
%                                     tempSM_fine = sm_fine(row,col,t-k+1:t-1); tempSM_fine = tempSM_fine(:);
%                                     tempSM_fine = [tempSM_fine;NaN];
%                                     tempSM_fine_z = (tempSM_fine-nanmean(tempSM_fine))./nanstd(tempSM_fine);
%                                     
%                                     tempVI_fine = vi_fine(row,col,t-k+1:t); tempVI_fine = tempVI_fine(:);
%                                     tempVI_fine_z = (tempVI_fine-nanmean(tempVI_fine))./nanstd(tempVI_fine);
%                                     
%                                     sum_productSM_VI = nansum(tempSM_fine_z.*tempVI_fine_z);
%                                     
% %                                     tempDataset = [tempSM_coarse, tempVI_coarse, tempSM_fine, tempVI_fine];
% %                                     [any_nan_rows, ~] = find(isnan(tempDataset));
% %                                     tempDataset(any_nan_rows,:) = [];
% %                                     
% %                                     x = tempDataset(:,1);
% %                                     y = tempDataset(:,2);
% %                                     z = tempDataset(:,3);
% %                                     
% %                                     partialcorr(x,y,z)
% %                                     
%                                     
% %                                     LP_coarse = nanmean(tempSM_coarse)/tempVI_coarse;                                            
% %                                     meanSM_fine = nanmean(tempSM_fine);                                    
%                                     
%                                     if isnan(sum_productSM_VI) ~= 1 &&...
%                                             isnan(nanstd(tempSM_fine)) ~= 1 && isnan(nanmean(tempSM_fine)) ~= 1     
%                                                                                 
%                                         noObs = sum(~isnan(tempSM_fine_z.*tempVI_fine_z));
%                                         tempValue = ...
%                                             (noObs*R_coarse - sum_productSM_VI)/tempVI_fine_z(end,1);                                        
%                                         tempValue = tempValue*nanstd(tempSM_fine) + nanmean(tempSM_fine);
%                                         
%                                         temp_sm_fine(row,col) = tempValue;                                        
%                                         
% %                                         LP_opt = fun_opt_LP(LP_coarse, tempvi(row,col), tempSM_coarse, tempSM_fine);
% %                                         temp_sm_fine(row,col) =...
% %                                             (LP_coarse*tempvi(row,col))*k - meanSM_fine*(k-1);       
%                                         
% %                                           tempLP = [tempLP;LP_coarse,LP_opt];
%                                         
%                                     end
%                                     
%                                 end
%                             end
%                             
%                             try
%                                 temp_sm_fine=deleteoutliers(temp_sm_fine,0.01,1);
%                                 temp_sm_fine=knnimpute(temp_sm_fine);
%                             catch
%                             end
%                             
%                             % ad hoc scaling
%                             max_sm = max(temp_sm_fine(:)); min_sm = min(temp_sm_fine(:));
%                             %                             mean_sm = nanmean(temp_sm_fine(:)); std_sm = nanstd(temp_sm_fine(:));
%                             
%                             temp_sm_fine = ... % Reasonable scatters
%                                 (temp_sm_fine - min_sm)./(max_sm - min_sm)*...
%                                 (max_SM - min_SM) + min_SM;
% %                             temp_sm_fine = ...
% %                                 (temp_sm_fine - mean_sm).*std_recent_sm/std_sm + mean_recent_sm;
%                             
% %                             temp_sm_fine = ...
% %                                 (temp_sm_fine - min_sm)./(max_sm - min_sm)*...
% %                                 (max_recent_sm-min_recent_sm)+min_recent_sm;
%                             
% %                             temp_sm_fine = ...
% %                                 (temp_sm_fine - min_sm)./(max_sm - min_sm)*std_recent_sm+min_recent_sm;
%                             
% %                             mean_sm = nanmean(temp_sm_fine(:)); std_sm = nanstd(temp_sm_fine(:));                            
% %                             temp_sm_fine = ...
% %                                 (temp_sm_fine - mean_sm).*std_SM/std_sm + mean_SM;
%                             
% %                             max_sm = max(temp_sm_fine(:)); min_sm = min(temp_sm_fine(:));     
% %                             temp_sm_fine = ...
% %                                 (temp_sm_fine - min_sm)./(max_sm - min_sm)*(adhoc_max-adhoc_min)+adhoc_min;
%                             
%                             noObs = sum(~isnan(temp_sm_fine(:)));
%                             temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(temp_sm_fine(:))).*temp_sm_fine;                            
%                             
%                         end
%                         
%                         sm_fine(:,:,t) = temp_sm_fine;                        
%                     end
%                 end
%                 t = t + 1;
%                 toc
%             end
%             
%             if sub_stn == 1
%                 data_datenum(1:startDate_pro_idx-1,:)= [];
%             end
%             sm_insitu_pt(1:startDate_pro_idx-1,:)= [];
%             sm_coarse_pt = sm_coarse_stn(:); sm_coarse_pt(1:startDate_pro_idx-1,:)= [];
%             sm_fine_pt = sm_fine(i_stn,j_stn,:); sm_fine_pt = sm_fine_pt(:); sm_fine_pt(1:k,:)=[];
%             sm_fine_all = sm_fine; sm_fine_all(:,:,1:k)=[];
%                      
%             [Rc, ~] = corrcoef(sm_insitu_pt, sm_coarse_pt, 'rows', 'pairwise'); Rc=Rc(2,1);
%             [Rf, ~] = corrcoef(sm_insitu_pt, sm_fine_pt, 'rows', 'pairwise'); Rf=Rf(2,1);
%             
%             stn_inform{sub_stn, 15} = Rc;
%             stn_inform{sub_stn, 16} = Rf;
%             
%             tempDataset = [data_datenum,... % 1
%                 sm_insitu_pt,sm_coarse_pt,sm_fine_pt]; % 2,3,4            
%             
%             stn_inform{sub_stn, 17} = tempDataset;
%             stn_inform{sub_stn, 18} = sm_fine_all;            
%             
%             if isnan(Rf) == 1
%                 empty_substn = [empty_substn;sub_stn];
%             end                
%             
%         elseif isempty(theIdx) ~= 1
%             sm_insitu_pt(1:startDate_pro_idx-1,:)= [];
%             
%             tempDataset = stn_inform{theIdx, 17};
%             
%             sm_coarse_pt = tempDataset(:,3);
%             sm_fine_pt = tempDataset(:,4);
%             sm_fine_all = stn_inform{theIdx, 18};
%             
%             [Rc, ~] = corrcoef(sm_insitu_pt, sm_coarse_pt, 'rows', 'pairwise'); Rc=Rc(2,1);
%             [Rf, ~] = corrcoef(sm_insitu_pt, sm_fine_pt, 'rows', 'pairwise'); Rf=Rf(2,1);
%             
%             stn_inform{sub_stn, 15} = Rc;
%             stn_inform{sub_stn, 16} = Rf;
%             
%             tempDataset = [data_datenum,... % 1
%                 sm_insitu_pt,sm_coarse_pt,sm_fine_pt]; % 2,3,4            
%             
%             stn_inform{sub_stn, 17} = tempDataset;
%             stn_inform{sub_stn, 18} = sm_fine_all;
%             
%             if isnan(Rf) == 1
%                 empty_substn = [empty_substn;sub_stn];
%             end
%             
%         end        
%         
%     else
%         empty_substn = [empty_substn;sub_stn];
%         
%     end
%     
% end
% 
% if isempty(empty_substn) ~= 1; stn_inform(empty_substn,:) = []; end
% 
% DataSet = stn_inform;
% 
% % Save results
% if isempty(DataSet) == 0    
%     save_filename = [outputFolder,'/',...
%         'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
%     save(save_filename,'DataSet','-v7.3');    
% end
% 
% end % End of function