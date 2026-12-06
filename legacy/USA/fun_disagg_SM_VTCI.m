function fun_disagg_SM_VTCI(STEP,RES,SM,VI,DMTH,VTYP,KTYP,...
    indices,all_stn_inform, outputFolder,min_obs, startDate_pro,endDate_pro)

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

    if STEP > 1
        temp0 = [];
        for i = 1:STEP:size(date_list_selected,1)
            tempdata0 = sm_insitu_pt(i:i+STEP-1,1);
            temp0 = [temp0;nanmean(tempdata0)];

        end

        sm_insitu_pt = temp0;
    end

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

    filePath = [VI,'_VTCI',VTYP,'_',RES,'_daily_simplest',...
        '/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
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
        rowStart_region,colStart_region,i_stn,j_stn,stn_ele, stn_dth];  % 8 - 13
    
    stn_clay = all_stn_inform{stnidx,14};
    stn_sand = all_stn_inform{stnidx,15};
    stn_silt = all_stn_inform{stnidx,16};
    
    stn_inform(sub_stn, 21:23) = {stn_clay,stn_sand,stn_silt};

    % Loading Rs with windows
    %     fullPath = ['Results_datasets\R_',SM,'_',VI,'_VTCI',VTYP,'.mat'];
    %     load(fullPath); var_name = whos('-file',fullPath);
    %     var_name = var_name.name; eval(['R = ',var_name,';']); eval(['clear ',var_name,';']);
    %     R_stn = R(ROW_stn,COL_stn,:); R_stn = R_stn(:);

    load(['Results_datasets\K_',SM,'_',VI,'_VTCI',VTYP,KTYP,'.mat'])
    k = K(ROW_stn,COL_stn);
    k = round(k/STEP);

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

        % Coarse VTCI
        fullPath = ['VTCI_',VI,VTYP,'_COA_simplest.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['VTCI_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
        vtci_coarse_stn = VTCI_coarse(ROW_stn,COL_stn,:); vtci_coarse_stn=vtci_coarse_stn(:);

        if STEP > 1
            temp1 = []; temp2 = [];
            for i = 1:STEP:size(date_list_selected,1)
                tempdata1 = sm_coarse_stn(i:i+STEP-1,1);
                temp1 = [temp1;nanmean(tempdata1)];

                tempdata2 = vtci_coarse_stn(i:i+STEP-1,1);
                temp2 = [temp2;nanmean(tempdata2)];

            end

            sm_coarse_stn = temp1;
            vtci_coarse_stn = temp2;
        end

        % LP calculation
        x = vtci_coarse_stn;
        y = sm_coarse_stn;
        [opt_decay,opt_k,LP_coarse,Rsquared,~] = fun_opt_K(k,x,y,0);
        
        k = round(opt_k);
        
        stn_inform{sub_stn, 14} = Rsquared;

%         R_SM_VI = corrcoef(x,y,'rows','pairwise'); R_SM_VI = R_SM_VI(2,1);
%         stn_inform{sub_stn, 14} = R_SM_VI;

        % MODIS VI based VTCI at fine spatial scale
        fullPath = [VI,'_VTCI',VTYP,'_',RES,'_daily_simplest',...
            '/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vtci_fine = ',var_name,';']); eval(['clear ',var_name,';']);

        kk = 1;
        temp3 = NaN*ones(noCells, noCells, size(vtci_coarse_stn,1));
        for i = 1:STEP:size(date_list_selected,1)

            tempdata3 = vtci_fine(:,:,i:i+STEP-1);
            temp3(:,:,kk) = nanmean(tempdata3,3);

            kk = kk +1;

        end
        vtci_fine = temp3;

        theIdx = [];
        if sub_stn > 1
            rowAll = cell2mat(stn_inform(1:sub_stn-1, 6));
            colAll = cell2mat(stn_inform(1:sub_stn-1, 7));
            theIdx = find(row_stn == rowAll & col_stn == colAll);
            if isempty(theIdx) ~= 1; theIdx = theIdx(1,1); end
        end

        if isempty(theIdx) == 1
            t = 1;
            sm_fine = single(NaN*ones(noCells,noCells,noSteps+k));
            for com_date = startDate_pro_idx-k:endDate_pro_idx
                tic
                tempvtci = vtci_fine(:,:,com_date);

                if strcmp(DMTH,'_PRO') == 1 % Time-independent appraoch

                    noObs = sum(~isnan(tempvtci(:)));
                    sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvtci(:))).*tempvtci;

                else % Time-dependent appraoch

                    if t <= k && isnan(sm_coarse_stn(com_date,1)) ~= 1 % for warming-up period

                        noObs = sum(~isnan(tempvtci(:)));
                        sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvtci(:))).*tempvtci;

                    elseif t > k  && isnan(sm_coarse_stn(com_date,1)) ~= 1 % after warming-up period              
                        
                        tempSM_coarse = sm_coarse_stn(com_date-k+1:com_date,1);
                        [~,~,ci,~] = ttest(tempSM_coarse(:));
                        interval_coarse = (ci(2)-ci(1))/2;                  
                        
                        firstSM_coarse = sm_coarse_stn(com_date-k,1);
                        
                        if interval_coarse > 0.2 ||  isnan(LP_coarse) == 1 || ...
                                isnan(opt_decay) == 1 || isnan(opt_k) == 1 || ...
                                isnan(firstSM_coarse) == 1
                            
                            noObs = sum(~isnan(tempvtci(:)));
                            temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvtci(:))).*tempvtci;

                        else
                                                        
                            temp_sm_fine_vtci =single(sm_coarse_stn(com_date,1)*ones(noCells,noCells)); 
                            
                            temp_sm_fine =  single(NaN*ones(noCells,noCells)); 
                            for row = 1:noCells
                                for col = 1:noCells
                                    
                                    tempVTCI_fine = vtci_fine(row,col, t-k+1:t); tempVTCI_fine = tempVTCI_fine(:);
                                    delta_VTCI = tempVTCI_fine(end,1) - tempVTCI_fine(end-1,1);
                                    
                                    tempSM_fine1 = sm_fine(row,col, t-k:t-1); tempSM_fine1 = tempSM_fine1(:);
                                    weight_1 = [];
                                    for j = 1:size(tempSM_fine1,1)
                                        weight_1 = [weight_1;opt_decay^(size(tempSM_fine1,1)-j)];                                        
                                    end
                                    
                                    data_all1 = [weight_1.*tempSM_fine1,weight_1];                                    
                                    [any_nan_rows, ~] = find(isnan(data_all1));
                                    data_all1(any_nan_rows,:) = [];                                    
                                    avg_tempSM_fine1 =sum(data_all1(:,1))/sum(data_all1(:,2));
                                    
                                    tempSM_fine2 = sm_fine(row,col, t-k+1:t); tempSM_fine2 = tempSM_fine2(:);
                                    weight_2 = [];
                                    for j = 1:size(tempSM_fine2,1)
                                        weight_2 = [weight_2;opt_decay^(size(tempSM_fine2,1)-j)];                                        
                                    end
                                    
                                    data_all2 = [weight_2.*tempSM_fine2,weight_2];                                    
                                    [any_nan_rows, ~] = find(isnan(data_all2));
                                    data_all2(any_nan_rows,:) = [];                                    
                                    sum_weight = sum(data_all2(:,2))+1;
                                    sum_weiSM = sum(data_all2(:,1));
                                    
                                    if isnan(avg_tempSM_fine1) ~= 1 &&...
                                            sum_weight > 1 && sum_weiSM > 0 &&...
                                            isnan(tempSM_fine1(1)) ~= 1
                                        
                                        temp_sm_fine(row,col) =...
                                            sum_weight*(LP_coarse*delta_VTCI+avg_tempSM_fine1) - sum_weiSM;                                            
                                        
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
                                    temp_sm_fine(temp_sm_fine<0 | temp_sm_fine>0.99) = NaN;
                                    
                                    try
                                        temp_sm_fine=knnimpute(temp_sm_fine);
                                    catch
                                    end
                                    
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

% function fun_disagg_SM_VTCI(STEP,RES,SM,VI,DMTH,VTYP,KTYP,...
%     indices,all_stn_inform, outputFolder,min_obs, startDate_pro,endDate_pro)
% 
% warning('off','all')
% 
% % thR = 0.1;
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
% cellSizeRatio =cellSizeCoarse/cellSizeFine;
% noCells = round(cellSizeRatio);
% 
% date_list = FUN_GenDateList(2010, 2020);
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% start_IDX = find(startDate_pro == date_list_selected(:,1));
% 
% data_datenum =[];
% for i = 1:size(date_list_selected,1)
%     DateString = [num2str(date_list_selected(i,1)), '013000']; % Descending
%     tempDN = datenum(DateString,'yyyymmddHHMMSS');
%     data_datenum =[data_datenum;tempDN];
% 
% end
% 
% temp = [];
% for i = 1:STEP:size(date_list_selected,1)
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
%     if STEP > 1
%         temp0 = [];
%         for i = 1:STEP:size(date_list_selected,1)
%             tempdata0 = sm_insitu_pt(i:i+STEP-1,1);
%             temp0 = [temp0;nanmean(tempdata0)];
% 
%         end
% 
%         sm_insitu_pt = temp0;
%     end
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
%     filePath = [VI,'_VTCI',VTYP,'_',RES,'_daily_simplest',...
%         '/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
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
%     % Loading Rs with windows
%     %     fullPath = ['Results_datasets\R_',SM,'_',VI,'_VTCI',VTYP,'.mat'];
%     %     load(fullPath); var_name = whos('-file',fullPath);
%     %     var_name = var_name.name; eval(['R = ',var_name,';']); eval(['clear ',var_name,';']);
%     %     R_stn = R(ROW_stn,COL_stn,:); R_stn = R_stn(:);
% 
%     load(['Results_datasets\K_',SM,'_',VI,'_VTCI',VTYP,KTYP,'.mat'])
%     k = K(ROW_stn,COL_stn);
%     k = round(k/STEP);
% 
%     nr_non_nans = sum(~isnan(VAR.SOILM(:,1)));
%     if nr_non_nans >= min_obs % && isnan(RatK) ~= 1
%         % RS SM - coarse
%         fullPath = [SM, '_raw.mat'];
%         load(fullPath); var_name = whos('-file',fullPath);
%         var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
%         if strcmp(SM,'LPRM') == 1
%             sm_coarse = sm_coarse/100;
%         end
%         sm_coarse_stn = sm_coarse(ROW_stn,COL_stn,:); sm_coarse_stn = sm_coarse_stn(:);
% 
% 
%         % 'LP' Loading linear parameter
%         %         fullPath = ['Results_datasets\LP_',SM,'_',VI,'_VTCI',VTYP,KTYP,'.mat'];
%         %         load(fullPath); var_name = whos('-file',fullPath);
%         %         var_name = var_name.name; eval(['linear_para = ',var_name,';']); eval(['clear ',var_name,';']);
%         %         LP_pre = linear_para(ROW_stn,COL_stn,:); LP_pre=LP_pre(:);
%         %         LP_pre = smoothn(LP_pre,'robust');
%         %         LP_pre_mean = nanmean(LP_pre);
%         %         LP_pre_std = nanstd(LP_pre);
% 
%         % Coarse VTCI
%         fullPath = ['VTCI_',VI,VTYP,'_COA_simplest.mat'];
%         load(fullPath); var_name = whos('-file',fullPath);
%         var_name = var_name.name; eval(['VTCI_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
%         vtci_coarse_stn = VTCI_coarse(ROW_stn,COL_stn,:); vtci_coarse_stn=vtci_coarse_stn(:);
% 
%         if STEP > 1
%             temp1 = []; temp2 = [];
%             for i = 1:STEP:size(date_list_selected,1)
%                 tempdata1 = sm_coarse_stn(i:i+STEP-1,1);
%                 temp1 = [temp1;nanmean(tempdata1)];
% 
%                 tempdata2 = vtci_coarse_stn(i:i+STEP-1,1);
%                 temp2 = [temp2;nanmean(tempdata2)];
% 
%             end
% 
%             sm_coarse_stn = temp1;
%             vtci_coarse_stn = temp2;
%         end
% 
%         % LP calculation
%         x = vtci_coarse_stn;
%         y = sm_coarse_stn;
%         %         y = m_avg(y,k);
%         %         mdl = fitlm(x,y,'Intercept',false);
%         %         LP_coarse = round(table2array(mdl.Coefficients(1,1)),2); % Slope
%         %         Rsquared  = mdl.Rsquared.Ordinary;
%         %         RsquaredatK = Rsquared;
%         %         stn_inform{sub_stn, 14} = RsquaredatK;
% 
%         R_SM_VI = corrcoef(x,y,'rows','pairwise'); R_SM_VI = R_SM_VI(2,1);
%         stn_inform{sub_stn, 14} = R_SM_VI;
% 
%         % MODIS VI based VTCI at fine spatial scale
%         fullPath = [VI,'_VTCI',VTYP,'_',RES,'_daily_simplest',...
%             '/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
%         load(fullPath); var_name = whos('-file',fullPath);
%         var_name = var_name.name; eval(['vtci_fine = ',var_name,';']); eval(['clear ',var_name,';']);
% 
%         kk = 1;
%         temp3 = NaN*ones(noCells, noCells, size(vtci_coarse_stn,1));
%         for i = 1:STEP:size(date_list_selected,1)
% 
%             tempdata3 = vtci_fine(:,:,i:i+STEP-1);
%             temp3(:,:,kk) = nanmean(tempdata3,3);
% 
%             kk = kk +1;
% 
%         end
%         vtci_fine = temp3;
% 
%         theIdx = [];
%         if sub_stn > 1
%             rowAll = cell2mat(stn_inform(1:sub_stn-1, 6));
%             colAll = cell2mat(stn_inform(1:sub_stn-1, 7));
%             theIdx = find(row_stn == rowAll & col_stn == colAll);
%             if isempty(theIdx) ~= 1; theIdx = theIdx(1,1); end
%         end
% 
%         if isempty(theIdx) == 1
%             t = 1;
%             sm_fine = single(NaN*ones(noCells,noCells,noSteps+k));
%             for com_date = startDate_pro_idx-k:endDate_pro_idx
%                 tic
%                 tempvtci = vtci_fine(:,:,com_date);
% 
%                 if strcmp(DMTH,'_PRO') == 1 % Time-independent appraoch
% 
%                     noObs = sum(~isnan(tempvtci(:)));
%                     sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvtci(:))).*tempvtci;
% 
%                 else % Time-dependent appraoch
% 
%                     if t <= k && isnan(sm_coarse_stn(com_date,1)) ~= 1 % for warming-up period
% 
%                         noObs = sum(~isnan(tempvtci(:)));
%                         sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvtci(:))).*tempvtci;
% 
%                     elseif t > k  && isnan(sm_coarse_stn(com_date,1)) ~= 1 % after warming-up period
% 
% %                         no_neigh = 1;
% %                         
% %                         row_start = ROW_stn - no_neigh; row_start(row_start<1) = 1;
% %                         row_end = ROW_stn + no_neigh; row_end(row_end>101) = 101;
% %                         
% %                         col_start = COL_stn - no_neigh; col_start(col_start<1) = 1;
% %                         col_end = COL_stn + no_neigh; col_end(col_end>233) = 233;
% %                         
% %                         tempSM_coarse_spatial =...
% %                             sm_coarse(row_start:row_end,col_start:col_end,com_date);                        
%                         
%                         tempSM_coarse = sm_coarse_stn(com_date-k+1:com_date,1);
%                         [~,~,ci,~] = ttest(tempSM_coarse(:));
%                         interval_coarse = (ci(2)-ci(1))/2;
% 
%                         tempVTCI_coarse = vtci_coarse_stn(com_date-k+1:com_date,1);
% 
% %                         [R_coarse, ~] = corrcoef(tempSM_coarse, tempVTCI_coarse,'rows','pairwise');
% %                         R_coarse = R_coarse(2,1); % p_coarse = p_coarse(2,1);
%                         
%                         max_SM = nanmean(sm_coarse_stn)+2*nanstd(sm_coarse_stn); min_SM = 0;
%                         
%                         if interval_coarse > 0.2 || isnan(max_SM) == 1 || isnan(min_SM) == 1 %||...
% %                                 isnan(R_coarse) == 1 %|| ...
%                             
%                             noObs = sum(~isnan(tempvtci(:)));
%                             temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvtci(:))).*tempvtci;
% 
%                         else
% 
%                             temp_sm_fine =  single(NaN*ones(noCells,noCells));
%                             for row = 1:noCells
%                                 for col = 1:noCells
% 
%                                     tempSM_fine = sm_fine(row,col,t-k+1:t-1); tempSM_fine = tempSM_fine(:);
%                                     tempSM_fine = [tempSM_fine;NaN];
%                                     tempSM_fine_z = (tempSM_fine-nanmean(tempSM_fine))./nanstd(tempSM_fine);
% 
%                                     tempVTCI_fine = vtci_fine(row,col,t-k+1:t); tempVTCI_fine = tempVTCI_fine(:);
%                                     tempVTCI_fine_z = (tempVTCI_fine-nanmean(tempVTCI_fine))./nanstd(tempVTCI_fine);
% 
%                                     mean_productSM_VTCI = nanmean(tempSM_fine_z(1:end-1,1).*tempVTCI_fine_z(1:end-1,1));
%                                     
% %                                     [R_fine, ~] = corrcoef(tempSM_fine, tempVTCI_fine,'rows','pairwise');
% %                                     R_fine = R_fine(2,1); % p_coarse = p_coarse(2,1);
% 
%                                     % LP_coarse = nanmean(tempSM_coarse)/tempVTCI_coarse;
%                                     % meanSM_fine = nanmean(tempSM_fine);
% 
%                                     if isnan(mean_productSM_VTCI) ~= 1 &&...
%                                             isnan(nanstd(tempSM_fine)) ~= 1 &&...
%                                             isnan(nanmean(tempSM_fine)) ~= 1 
% 
% %                                         tempValue = ...
% %                                             (k*R_coarse - (k-1)*mean_productSM_VTCI)/tempVTCI_fine_z(end,1);
% 
%                                         noObs = sum(~isnan(tempSM_fine_z.*tempVTCI_fine_z));
%                                         tempValue = ...
%                                             ((noObs+1)*R_coarse - noObs*mean_productSM_VTCI)/tempVTCI_fine_z(end,1);
% 
%                                         tempValue = tempValue*nanstd(tempSM_fine) + nanmean(tempSM_fine);                                        
%                                         temp_sm_fine(row,col) = tempValue;
% 
% %                                         temp_sm_fine(row,col) =...
% %                                              (LP_coarse*tempvtci(row,col))*k - meanSM_fine*(k-1);
% 
%                                     end
% 
%                                 end
%                             end
%                             
%                             temp_sm_fine(temp_sm_fine>max_SM) = max_SM;
%                             temp_sm_fine(temp_sm_fine<min_SM) = min_SM;
% 
% %                             try
% %                                 temp_sm_fine=deleteoutliers(temp_sm_fine,0.05,1);
% %                                 temp_sm_fine=knnimpute(temp_sm_fine);                                
% %                             catch
% %                             end
%                             
%                             % Interim scaling
% %                             max_sm = max(temp_sm_fine(:)); min_sm = min(temp_sm_fine(:));
% % %                             mean_sm = nanmean(temp_sm_fine(:)); std_sm = nanstd(temp_sm_fine(:));
% %                             
% %                             temp_sm_fine = ... % Reasonable scatters
% %                                 ((temp_sm_fine - min_sm)./(max_sm - min_sm)).*...
% %                                 (max_SM - min_SM) + min_SM;
% 
%                              noObs = sum(~isnan(temp_sm_fine(:)));
%                              temp_sm_fine = (noObs*sm_coarse_stn(com_date,1)/nansum(temp_sm_fine(:))).*temp_sm_fine;
%                              
%                              temp_sm_fine_vtci = tempvtci;
%                              temp_sm_fine_vtci(~isnan(temp_sm_fine)) = NaN;
%                              noObs = sum(~isnan(temp_sm_fine_vtci(:)));
%                              temp_sm_fine_vtci = (noObs*sm_coarse_stn(com_date,1)/nansum(temp_sm_fine_vtci(:))).*temp_sm_fine_vtci;
%                              
%                              temp_sm_fine(isnan(temp_sm_fine)) = temp_sm_fine_vtci(isnan(temp_sm_fine));
% 
%                         end
% 
%                         sm_fine(:,:,t) = temp_sm_fine;
% 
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