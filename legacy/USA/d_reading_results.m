% Scriped by : Seokhyeon Kim
% Date : 25-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

minObs = 100;
a = [];
% Time step in days

load('Results_MED_LPRM_NDVI_VTCI_ClearDay_GRID_000_1.mat')
LST_condition = [cell2mat(Dataset_all(:,4)),...
    round(cell2mat(Dataset_all(:,5)),4),...
    round(cell2mat(Dataset_all(:,29)),4)];

load('Results_MED_LPRM_NDVI_MEM_const10_1_compare.mat')
MD_result = [cell2mat(Dataset_all(:,10)),...
    cell2mat(Dataset_all(:,12)),...
    cell2mat(Dataset_all(:,14)),...
    cell2mat(Dataset_all(:,16))];    

load('VmaxTminT_NDVI_GRID_simplest.mat')

for STEP = 1%[1, 2, 4, 8, 16, 32];
    
    % Spatial resolution
    RES = 'MED'; % 'FINE' (250 m) or 'MED' (1 km)
    
    % RS soil moisture
    SM = 'LPRM'; % 'JAXA' or 'LPRM'
    
    % MODIS VI
    VI = 'NDVI'; % 'NDVI' or 'EVI'
    
    % Disaggregation method
    DMTH = '_PRO'; % '_MEM' or '_PRO'
    
    % VTCI type
    VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', '_INT', []
    
    % Inversing or not
    ITYP = []; % '_INV' or []
    
    % k type
    kconst = 10;
    KTYP =  ['_const',num2str(kconst)]; % '_absmax', '_max', ['_const',num2str(kconst)]
    
    % Folder of disaggregated SM
    if isempty(VTYP) ~= 1
        if strcmp(DMTH,'_MEM') == 1
            inputFolder = [RES,'_SM_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,KTYP,'_',num2str(1)];
        else
            inputFolder = [RES,'_SM_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,'_',num2str(1)];
        end
    else
        if strcmp(DMTH,'_MEM') == 1
            inputFolder = [RES,'_SM_',SM,'_',VI,DMTH,VTYP,ITYP,KTYP,'_',num2str(1)];
        else
            inputFolder = [RES,'_SM_',SM,'_',VI,DMTH,VTYP,ITYP,'_',num2str(1)];
        end
    end
    
    % if isempty(VTYP) ~= 1
    %     fullPath = ['Results_datasets/','R_',SM,'_',VI,'_VTCI',VTYP,'.mat'];
    % else
    %     fullPath = ['Results_datasets/','R_',SM,'_',VI,VTYP,'.mat'];
    % end
    % load(fullPath); var_name = whos('-file',fullPath);
    % var_name = var_name.name; eval(['Rs = ',var_name,';']); eval(['clear ',var_name,';']);
    
    if isempty(VTYP) ~= 1
        if strcmp(DMTH,'_MEM') == 1
            load(['Results_datasets\K_',SM,'_',VI,'_VTCI',VTYP,KTYP,'.mat'])
        else
            K = single(ones(101,233));
        end
    else
        if strcmp(DMTH,'_MEM') == 1
            load(['Results_datasets\K_',SM,'_',VI,VTYP,KTYP,'.mat'])
        else
            K = single(ones(101,233));
        end
    end
    
    load('DEM.mat')
    load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
    tc = tc(163:263,221:453);
    load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
    wf = wf(163:263,221:453);
    
    date_list = FUN_GenDateList(2010, 2020);
    startInd = find(20120801 == date_list(:,1)); % Start date of timeseries
    endInd = find(20151231 == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    start_IDX = find(20130101 == date_list_selected(:,1));
    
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
    
    % Start and end date of study period
    startDN = datenum([num2str(20130101), '013000'],'yyyymmddHHMMSS');
    temp_abs = abs(startDN - data_datenum);
    [~, startDate_pro_idx] = min(temp_abs); %index of closest value
    
    endDN = datenum([num2str(20151231), '013000'],'yyyymmddHHMMSS');
    temp_abs = abs(endDN - data_datenum);
    [~, endDate_pro_idx] = min(temp_abs); %index of closest value
    noSteps = endDate_pro_idx - startDate_pro_idx + 1;
    
    if isempty(VTYP) ~= 1
        fullPath = ['VTCI_',VI,VTYP,'_COA_simplest','.mat'];
    else
        fullPath = [VI,'_COA_smoothn_daily','.mat'];
    end
    load(fullPath); var_name = whos('-file',fullPath);
    var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
    vi_coarse(:,:,1:start_IDX-1) = [];
    
    fullPath = 'MODIS_lst_smoothn_simplest.mat';
    load(fullPath); var_name = whos('-file',fullPath);
    var_name = var_name.name; eval(['lst = ',var_name,';']); eval(['clear ',var_name,';']);
    lst(:,:,1:start_IDX-1) = [];
    
    fullPath = 'LPRM_od6.mat';
    load(fullPath); var_name = whos('-file',fullPath);
    var_name = var_name.name; eval(['od6 = ',var_name,';']); eval(['clear ',var_name,';']);
    
    folderList = dir(inputFolder);
    no_cases = length(folderList);
    fileList = cell(no_cases-2,1);
    for i=3:no_cases
        fileList(i-2,1) = cellstr(folderList(i).name);
        
    end
    
    no_cases = length(fileList);
    Dataset_all ={};
    Networks_all = {};
    for i = 1:no_cases
        checkFileName = char(fileList{i,1});
        
        formatSpec = '%s %s';
        Details = textscan(checkFileName, formatSpec,...
            'Delimiter', '.');
        formatSpec = '%s %d32 %s %d32';
        Details = textscan(char(Details{1, 1}), formatSpec,...
            'Delimiter', '_');
        
        ROW_no = double(Details{1,2}); COL_no = double(Details{1,4});
        VT_stn = VT(ROW_no,COL_no,:); VT_stn = VT_stn(:); 
        
        %     R_stn = Rs(ROW_no,COL_no,:); R_stn = R_stn(:);
        %     R_stn = smooth(R_stn,0.2,'rloess');
        %     k_stn = K(ROW_no,COL_no);
        Ele_stn = DEM(ROW_no,COL_no);
        tc_stn = VT_stn(4);
        wf_stn = VT_stn(2);
%         tc_stn = tc(ROW_no,COL_no);
%         wf_stn = wf(ROW_no,COL_no);
        
        fullFileName = [inputFolder,'/',checkFileName];
        load(fullFileName); % DataSet
        [no_substns, ~] = size(DataSet);
        
        if no_substns >=2
            
            station_coord = [];
            for  sub_stn=1:no_substns
                station_coord =[station_coord; DataSet{sub_stn, 10}, DataSet{sub_stn, 11}];
                
            end
            
            station_coord_combined = unique(station_coord,'rows');
            
            if size(station_coord_combined,1) < no_substns
                stn_inform = [];
                for i = 1:size(station_coord_combined,1)
                    stn_ind = find(station_coord_combined(i,1) == station_coord (:,1) &...
                        station_coord_combined(i,2) == station_coord (:,2));
                    
                    details_all = []; insitu_all = [];
                    for j = 1:size(stn_ind,1)
                        details_all = [details_all;DataSet{stn_ind(j,1),2:17},DataSet{stn_ind(j,1),20}];
                        allTimeseries = DataSet{stn_ind(j,1), 18};
                        insitu_all = [insitu_all,allTimeseries(:,2)];
                        
                    end
                    details_all = nanmean(details_all,1);
                    insitu_all = nanmean(insitu_all,2);
                    
                    tempDataset = [allTimeseries(:,1),insitu_all,allTimeseries(:,3:4)];
                    
                    stn_inform{i, 1} = DataSet{stn_ind(1,1),1};
                    for k = 1:16
                        stn_inform{i, k+1} = single(details_all(1,k));
                    end
                    stn_inform{i, 18} = single(tempDataset);
                    stn_inform{i, 19} = single(DataSet{stn_ind(1,1),19});
                    stn_inform{i, 20} = single(details_all(1,end));
                    
                end
                
                DataSet =  stn_inform;
            end
            
        end
        
        [no_substns, ~] = size(DataSet);
        for  sub_stn=1:no_substns
            RsquaredatK =  DataSet{sub_stn,14}; RsquaredatK = single(RsquaredatK);
            if isnan(RsquaredatK) ~= 1
                
                tempLst = lst(ROW_no,COL_no,:); tempLst = tempLst(:);
                tempVi = vi_coarse(ROW_no,COL_no,:); tempVi = tempVi(:);
                tempOd6 = od6(ROW_no,COL_no,:); tempOd6 = tempOd6(:);
                tempDate =  DataSet{sub_stn, 18}(:,1);
                tempInsitu =  DataSet{sub_stn, 18}(:,2);
                tempCoarseSM =  DataSet{sub_stn, 18}(:,3);
                tempFineSM =  DataSet{sub_stn, 18}(:,4);
                
                if STEP >= 2
                    tempLst = [NaN*ones(start_IDX-1,1);tempLst];
                    tempVi = [NaN*ones(start_IDX-1,1);tempVi];
                    tempOd6 = [NaN*ones(start_IDX-1,1);tempOd6];
                    tempDate =  [NaN*ones(start_IDX-1,1);tempDate];
                    tempInsitu =  [NaN*ones(start_IDX-1,1);tempInsitu];
                    tempCoarseSM =  [NaN*ones(start_IDX-1,1);tempCoarseSM];
                    tempFineSM =  [NaN*ones(start_IDX-1,1);tempFineSM];
                    
                    temp0 = []; temp1 = []; temp2 = [];...
                        temp3 = []; temp4 = []; temp5 = [];temp6 = [];
                    for i = 1:STEP:size(date_list_selected,1)
                        tempdata0 = tempLst(i:i+STEP-1,1);
                        temp0 = [temp0;nanmean(tempdata0)];
                        
                        tempdata1 = tempVi(i:i+STEP-1,1);
                        temp1 = [temp1;nanmean(tempdata1)];
                        
                        tempdata2 = tempOd6(i:i+STEP-1,1);
                        temp2 = [temp2;nanmean(tempdata2)];
                        
                        tempdata3 = tempDate(i:i+STEP-1,1);
                        temp3 = [temp3;nanmean(tempdata3)];
                        
                        tempdata4 = tempInsitu(i:i+STEP-1,1);
                        temp4 = [temp4;nanmean(tempdata4)];
                        
                        tempdata5 = tempCoarseSM(i:i+STEP-1,1);
                        temp5 = [temp5;nanmean(tempdata5)];
                        
                        tempdata6 = tempFineSM(i:i+STEP-1,1);
                        temp6 = [temp6;nanmean(tempdata6)];
                        
                    end
                    
                    tempLst = temp0;
                    tempVi = temp1;
                    tempOd6 = temp2;
                    tempDate = temp3;
                    tempInsitu = temp4;
                    tempCoarseSM = temp5;
                    tempFineSM = temp6;
                    
                    tempLst(1:startDate_pro_idx-1,:)= [];
                    tempVi(1:startDate_pro_idx-1,:)= [];
                    tempOd6(1:startDate_pro_idx-1,:)= [];
                    tempDate(1:startDate_pro_idx-1,:)= [];
                    tempInsitu(1:startDate_pro_idx-1,:)= [];
                    tempCoarseSM(1:startDate_pro_idx-1,:)= [];
                    tempFineSM(1:startDate_pro_idx-1,:)= [];
                    
                end
                
                %             tempDataset = DataSet{sub_stn, 18};
                tempDataset = [tempDate,tempInsitu,tempCoarseSM,tempFineSM,...
                    tempLst, tempVi,tempOd6];
                tempDataset_ori = tempDataset;
                [any_nan_rows, ~] = find(isnan(tempDataset));
                tempDataset(any_nan_rows,2:end) = NaN;
                
                nr_nonnan = sum(~isnan(tempDataset(:,2)));
                
                % Station information
                stn_name = DataSet{sub_stn,1};
                formatSpec = '%s';
                Networks = textscan(stn_name, formatSpec,...
                    'Delimiter', '_');
                Networks = Networks{1, 1}{1, 1};
                Networks_all = [Networks_all;Networks];
                
                stn_lat = DataSet{sub_stn,2}; stn_lat = single(stn_lat);
                stn_lon = DataSet{sub_stn,3}; stn_lon = single(stn_lon);
                stn_ele = DataSet{sub_stn,12}; stn_ele = single(stn_ele);
                stn_dth = DataSet{sub_stn,13}; stn_dth = single(stn_dth);
                k_stn = DataSet{sub_stn,17}; k_stn = single(k_stn);
                sm_fine_all = DataSet{sub_stn,19}; sm_fine_all = single(sm_fine_all);
                decay_stn = DataSet{sub_stn,20}; decay_stn = single(decay_stn);
                try
                    clay_stn = DataSet{sub_stn,21}; clay_stn = single(clay_stn);
                    sand_stn = DataSet{sub_stn,22}; sand_stn = single(sand_stn);
                    silt_stn = DataSet{sub_stn,23}; silt_stn = single(silt_stn);
                    
                    [SC_stn, ~, SCINT_stn] = soil_classification(sand_stn/100, clay_stn/100, 'usda',0);
                    
                catch
                    clay_stn = NaN;
                    sand_stn = NaN;
                    silt_stn = NaN;
                    SC_stn = NaN;
                    SCINT_stn = NaN;
                end
                
                stn_inform = {ROW_no,COL_no,...
                    stn_name, stn_lat,stn_lon,stn_ele,stn_dth};
                
                dateNum = tempDataset(:,1); % 1: Date number
                sm_insitu = tempDataset(:,2); % 2: In-situ
                sm_coarse = tempDataset(:,3); % 3: Coarse SM
                sm_fine = tempDataset(:,4); % 4: Fine SM
                lst_coarse = tempDataset(:,5); % 5: LPRM lst
                mean_lst_coarse  = nanmean(lst_coarse);
                vi_stn = tempDataset(:,6); % 6: Coarse VI
                mean_vi_coarse  = nanmean(vi_stn);
                od_stn = tempDataset(:,7); % 7: optical depth C-band
                mean_od6  = nanmean(od_stn);
                
                % Correlation coefficients
                
                [corr_coarse_ori,~] = corrcoef(tempDataset_ori(:,2), tempDataset_ori(:,3),'rows','pairwise');
                corr_coarse_ori = corr_coarse_ori(2,1);
                
                [corr_coarse,~] = corrcoef(sm_insitu, sm_coarse,'rows','pairwise');
                corr_coarse = corr_coarse(2,1);
                [corr_fine,~] = corrcoef(sm_insitu, sm_fine,'rows','pairwise');
                corr_fine = corr_fine(2,1);
                
                % RMSE
                rmse_coarse = sqrt(nanmean((sm_insitu - sm_coarse).^2));
                rmse_fine = sqrt(nanmean((sm_insitu - sm_fine).^2));
                
                % Bias
                b_coarse = nanmean(sm_insitu) - nanmean(sm_coarse);
                b_fine = nanmean(sm_insitu) - nanmean(sm_fine);
                
                % unbiased RMSE
                unRmse_coarse = sqrt(rmse_coarse^2 - (b_coarse)^2);
                unRmse_fine = sqrt(rmse_fine^2 - (b_fine)^2);
                
                % data temporal coverage (%)
                sm_coarse_ori = tempDataset_ori(:,3); % 3: Coarse SM
                sm_fine_ori = tempDataset_ori(:,4); % 4: Fine SM
                data_percent = sum(~isnan(sm_fine_ori ))/sum(~isnan(sm_coarse_ori ))*100;
                
                temp = [stn_inform,... % 1 to 7
                    nr_nonnan,... % 8
                    corr_coarse, corr_fine,... % 9 to 10
                    rmse_coarse, rmse_fine,... % 11 to 12
                    b_coarse, b_fine,...% 13 to 14
                    unRmse_coarse, unRmse_fine,... % 15 to 16
                    mean_lst_coarse, mean_vi_coarse, mean_od6,k_stn,RsquaredatK,Ele_stn,tc_stn,wf_stn,... % 17 to 24
                    tempDataset_ori,...% 25
                    nanstd(sm_coarse),nanstd(sm_fine),sm_fine_all,... % 26,27,28
                    data_percent,decay_stn,clay_stn,sand_stn,silt_stn,SC_stn,SCINT_stn];  % 29,30,31,32,33,34,35
                
                if nr_nonnan >= minObs && corr_coarse_ori > 0.3
                    Dataset_all = [Dataset_all;temp];
                end
                
            end
        end
        
    end
    
    if size(Dataset_all,1) ~= 0
        
        if isempty(VTYP) ~= 1
            if strcmp(DMTH,'_MEM') == 1
                save_filename =...
                    ['Results_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,KTYP,'_',num2str(STEP),'.mat'];
            else
                save_filename =...
                    ['Results_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,'_',num2str(STEP),'.mat'];
            end
        else
            if strcmp(DMTH,'_MEM') == 1
                save_filename =...
                    ['Results_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,KTYP,'_',num2str(STEP),'.mat'];
            else
                save_filename =...
                    ['Results_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,'_',num2str(STEP),'.mat'];
            end
        end
        
        save(save_filename,'Dataset_all','-v7.3');% to be edited
        
        %% Coarse vs fine SM (with CORR)
        
%         x = MD_result(:,1);  % corr(in-situ, sm_coarse)
        x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
        y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)       
        
        c = []; % condition
        for i = 1:size(Dataset_all,1)
            
            temp_variables1 = Dataset_all{i, 25}(:,5);  
            temp_variables2 = Dataset_all{i, 25}(:,6);  
                            
            cv1 = nanstd(temp_variables1)/nanmean(temp_variables1); % LST            
            cv2 = nanstd(temp_variables2)/nanmean(temp_variables2); % VI
            
            c  =[c;nanstd(temp_variables2)];
         
%             c = [c;cv1/cv2];            
%             temp_variables = Dataset_all{i, 17};   
%            
%             c = [c;temp_variables];
            
        end
        
%         corrcoef(c,abs(y-x),'rows','pairwise')
        
        
        c = []; % condition
        for i = 1:size(Dataset_all,1)
            temp_lon = round(cell2mat(Dataset_all(i,4)),4);
            temp_lat = round(cell2mat(Dataset_all(i,5)),4);
            
            D = pdist2([temp_lon,temp_lat],LST_condition(:,1:2)); D = D';
            
            [~,temp_idx] =min(D);
            
            c = [c;round(LST_condition(temp_idx,3),2)];
            
        end
%         c = ones(size(y)); % dummy c
        
        figure; whitebg([217/255 217/255 217/255]);
        
        h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
        hold on
        scatter(x,y,a,c,'filles','o')
        
%         mdl = fitlm(x,y);
%         Intercept = table2array(mdl.Coefficients(1,1));
%         Slope = round(table2array(mdl.Coefficients(2,1)),2);
%         y_hat = predict(mdl,x);
%         [xx,ind] = sort(x);
%         h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
%         h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
        hold off
        
%         if strcmp(DMTH,'_MEM') == 1
%             map = [1,0,0];
%         else
%             map = [0,0,1];
%         end
%         map = [0,0,1];
%         map = cbrewer('div', 'RdYlBu',15);
        map = cbrewer('seq', 'YlGnBu',30);
        colormap(map)
        caxis([0 60])
%         caxis([0.05 0.35])
        cbar = colorbar;%('Ticks',[0:0.1:0.8]);
        
%         ylabel(cbar, ['CV_{LST}',' / ','CV_{NDVI}']);        
%         ylabel(cbar, 'Temporal std. of NDVI');        
        ylabel(cbar, 'Temporal coverage of LST (%)');
        
        % if isempty(VTYP) == 1
        %     ylabel(cbar, ['R_{25 km SM-',VI,'}']);
        % else
        %     ylabel(cbar, ['R_{25 km SM-VTCI}']);
        % end
        
        set(gca,'xlim',[0 1],'ylim',[0 1]);
        set(gca,'Xtick',0:0.2:1.0);
        set(gca,'Ytick',0:0.2:1.0);
        
        % ax = gca;
        % ax.XTickLabel = {[]};
        % ax.XTickLabel = {'0.0', '0.0', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        %
        % ax.YTickLabel = {[]};
        % ax.YTickLabel = {'', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        grid on
        axis square
        
        % if isempty(VTYP) == 1
        %     title(['R_',SM,'_',VI,'_',num2str(table2array(mdl.Coefficients(2,1)))],'interpreter','none');
        % else
        %     title(['R_',SM,'_',VI,'_VTCI',VTYP,'_',num2str(table2array(mdl.Coefficients(2,1)))],'interpreter','none');
        % end
        
        % if isempty(VTYP) == 1
        %     title(['R_',SM,'_',VI,'_',num2str(nanmean(y-x))],'interpreter','none');
        % else
        %     title(['R_',SM,'_',VI,'_VTCI',VTYP,'_',num2str(nanmean(y-x))],'interpreter','none');
        % end
        
        xlabel ('R_{in situ - MD}');
        ylabel ('R_{in situ - PD_{NDVI}}');
%         xlabel ('R_{in situ - 25 km SM}');


        
%         if strcmp(RES,'FINE') == 1
%             ylabel ('R_{in situ - 250 m SM}');
%             
%         elseif strcmp(RES,'MED') == 1
%             ylabel ('R_{in situ - 1 km SM}');
%             
%         end
        
%         hleg = legend([h1,h2],'1:1 line',['Linear regression (slope = ',num2str(Slope),')'],...
%             'Location','northwest');
        
        set(findall(gcf,'-property','FontSize'),'FontSize',15)
%         set(hleg,'FontSize',10)
        
        if isempty(VTYP) ~= 1
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','R_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','R_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,'_',num2str(STEP)];
            end
        else
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','R_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','R_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,'_',num2str(STEP)];
            end
        end
        
        % saveas(gcf,fullPath,'fig');
        saveas(gcf,fullPath,'tif');
        
        %% Coarse vs fine SM (with RMSE)
        
        x = cell2mat(Dataset_all(:,11));  % rmse(in-situ, sm_coarse)
        y = cell2mat(Dataset_all(:,12)); % rmse(in-situ, sm_fine)
        % c = cell2mat(Dataset_all(:,21)); % condition
        c = ones(size(y)); % dummy c
        
        figure; whitebg([1 1 1]);
        
        h1 = plot([0 1],[0 1],'k-.','linewidth',1);
        hold on
        scatter(x,y,a,c,'filles','o')
        
        mdl = fitlm(x,y);
        % Intercept = table2array(mdl.Coefficients(1,1));
        Slope = round(table2array(mdl.Coefficients(2,1)),2);
        y_hat = predict(mdl,x);
        [xx,ind] = sort(x);
        h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
        h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
        hold off
        
        if strcmp(DMTH,'_MEM') == 1
            map = [1,0,0];
        else
            map = [0,0,1];
        end
        colormap(map)
        % caxis([-1 1])
        % cbar = colorbar('Ticks',[-1:0.2:1]);
        
        % if isempty(VTYP) == 1
        %     ylabel(cbar, ['R_{25 km SM-',VI,'}']);
        % else
        %     ylabel(cbar, ['R_{25 km SM-VTCI}']);
        % end
        
        set(gca,'xlim',[0 1],'ylim',[0 1]);
        set(gca,'Xtick',0:0.2:1.0);
        set(gca,'Ytick',0:0.2:1.0);
        
        % ax = gca;
        % ax.XTickLabel = {[]};
        % ax.XTickLabel = {'0.0', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        %
        % ax.YTickLabel = {[]};
        % ax.YTickLabel = {'', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        grid on
        
        axis square
        
        % if isempty(VTYP) == 1
        %     title(['RMSE_',SM,'_',VI],'interpreter','none');
        % else
        %     title(['RMSE_',SM,'_',VI,'_VTCI',VTYP],'interpreter','none');
        % end
        
        xlabel ('RMSE_{in situ - 25 km SM}');
        
        if strcmp(RES,'FINE') == 1
            ylabel ('RMSE_{in situ - 250 m SM}');
            
        elseif strcmp(RES,'MED') == 1
            ylabel ('RMSE_{in situ - 1 km SM}');
            
        end
        
        hleg = legend([h1,h2],'1:1 line',['Linear regression (slope = ',num2str(Slope),')'],...
            'Location','northwest');
        
        set(findall(gcf,'-property','FontSize'),'FontSize',15)
        set(hleg,'FontSize',10)
        
        if isempty(VTYP) ~= 1
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','RMSE_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','RMSE_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,'_',num2str(STEP)];
            end
        else
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','RMSE_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','RMSE_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,'_',num2str(STEP)];
            end
        end
        
        % saveas(gcf,fullPath,'fig');
        saveas(gcf,fullPath,'tif');
        
        %% Coarse vs fine SM (with BIAS)
        
        x = cell2mat(Dataset_all(:,13));  % bias(in-situ, sm_coarse)
        y = cell2mat(Dataset_all(:,14)); % bias(in-situ, sm_fine)
        % c = cell2mat(Dataset_all(:,21)); % condition
        c = ones(size(y)); % dummy c
        
        figure; whitebg([1 1 1]);
        
        h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
        hold on
        scatter(x,y,a,c,'filles','o')
        
        mdl = fitlm(x,y);
        % Intercept = table2array(mdl.Coefficients(1,1));
        Slope = round(table2array(mdl.Coefficients(2,1)),2);
        y_hat = predict(mdl,x);
        [xx,ind] = sort(x);
        h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
        h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
        hold off
        
        if strcmp(DMTH,'_MEM') == 1
            map = [1,0,0];
        else
            map = [0,0,1];
        end
        colormap(map)
        % caxis([-1 1])
        % cbar = colorbar('Ticks',[-1:0.2:1]);
        
        % if isempty(VTYP) == 1
        %     ylabel(cbar, ['R_{25 km SM-',VI,'}']);
        % else
        %     ylabel(cbar, ['R_{25 km SM-VTCI}']);
        % end
        
        set(gca,'xlim',[-0.8 0.2],'ylim',[-0.8 0.2]);
        set(gca,'Xtick',-0.8:0.2:0.2);
        set(gca,'Ytick',-0.8:0.2:0.2);
        
        % ax = gca;
        % ax.XTickLabel = {[]};
        % ax.XTickLabel = {'0.0', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        %
        % ax.YTickLabel = {[]};
        % ax.YTickLabel = {'', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        grid on
        
        axis square
        
        % if isempty(VTYP) == 1
        %     title(['Bias_',SM,'_',VI],'interpreter','none');
        % else
        %     title(['Bias_',SM,'_',VI,'_VTCI',VTYP],'interpreter','none');
        % end
        
        xlabel ('Bias_{in situ - 25 km SM}');
        
        if strcmp(RES,'FINE') == 1
            ylabel ('Bias_{in situ - 250 m SM}');
            
        elseif strcmp(RES,'MED') == 1
            ylabel ('Bias_{in situ - 1 km SM}');
            
        end
        
        hleg = legend([h1,h2],'1:1 line',['Linear regression (slope = ',num2str(Slope),')'],...
            'Location','northwest');
        
        set(findall(gcf,'-property','FontSize'),'FontSize',15)
        set(hleg,'FontSize',10)
        
        if isempty(VTYP) ~= 1
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','Bias_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','Bias_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,'_',num2str(STEP)];
            end
        else
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','Bias_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','Bias_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,'_',num2str(STEP)];
            end
        end
        
        % saveas(gcf,fullPath,'fig');
        saveas(gcf,fullPath,'tif');
        
        %% Coarse vs fine SM (with ubRMSE)
        
        x = cell2mat(Dataset_all(:,15));  % bias(in-situ, sm_coarse)
        y = cell2mat(Dataset_all(:,16)); % bias(in-situ, sm_fine)
        c = ones(size(y)); % dummy c
        
        figure; whitebg([1 1 1]);
        
        h1 = plot([-1 1],[-1 1],'k-.','linewidth',1);
        hold on
        scatter(x,y,a,c,'filles','o')
        
        mdl = fitlm(x,y);
        % Intercept = table2array(mdl.Coefficients(1,1));
        Slope = round(table2array(mdl.Coefficients(2,1)),2);
        y_hat = predict(mdl,x);
        [xx,ind] = sort(x);
        h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
        h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
        hold off
        
        if strcmp(DMTH,'_MEM') == 1
            map = [1,0,0];
        else
            map = [0,0,1];
        end
        colormap(map);
        % caxis([-1 1])
        % cbar = colorbar('Ticks',[-1:0.2:1]);
        
        % if isempty(VTYP) == 1
        %     ylabel(cbar, ['R_{25 km SM-',VI,'}']);
        % else
        %     ylabel(cbar, ['R_{25 km SM-VTCI}']);
        % end
        
        set(gca,'xlim',[0 0.4],'ylim',[0 0.4]);
        set(gca,'Xtick',0:0.1:0.4);
        set(gca,'Ytick',0:0.1:0.4);
        
        % ax = gca;
        % ax.XTickLabel = {[]};
        % ax.XTickLabel = {'0.0', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        %
        % ax.YTickLabel = {[]};
        % ax.YTickLabel = {'', '', '0.2', '','0.4', '','0.6', '','0.8', '','1.0'};
        grid on
        
        axis square
        
        % if isempty(VTYP) == 1
        %     title(['ubRMSE_',SM,'_',VI],'interpreter','none');
        % else
        %     title(['ubRMSE_',SM,'_',VI,'_VTCI',VTYP],'interpreter','none');
        % end
        
        xlabel ('ubRMSE_{in situ - 25 km SM}');
        
        if strcmp(RES,'FINE') == 1
            ylabel ('ubRMSE_{in situ - 250 m SM}');
            
        elseif strcmp(RES,'MED') == 1
            ylabel ('ubRMSE_{in situ - 1 km SM}');
            
        end
        
        hleg = legend([h1,h2],'1:1 line',['Linear regression (slope = ',num2str(Slope),')'],...
            'Location','northwest');
        
        set(findall(gcf,'-property','FontSize'),'FontSize',15)
        set(hleg,'FontSize',10)
        
        if isempty(VTYP) ~= 1
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','ubRMSE_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','ubRMSE_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,'_',num2str(STEP)];
            end
        else
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','ubRMSE_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','ubRMSE_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,'_',num2str(STEP)];
            end
        end
        
        % saveas(gcf,fullPath,'fig');
        saveas(gcf,fullPath,'tif');
        
        %% Location of stations
        
        x = cell2mat(Dataset_all(:,9));  % corr(in-situ, sm_coarse)
        y = cell2mat(Dataset_all(:,10)); % corr(in-situ, sm_fine)
%         diffR =cell2mat(Dataset_all(:,30));
        diffR = x - y;

%         grades_diff = 0.7:0.02:1;
        grades_diff = -0.3:0.03:0.3;
        colorScheme = cbrewer('div', 'RdBu', 21);
        
        lat=-89.875:0.25:90;
        lon=-179.875:0.25:180;
        [lon, lat] = meshgrid(lon,lat);
        lat = flipud(lat);
        latlim = [24 50]; lonlim = [-125 -66]; % you can change this latlim and lonlim to define the window you want to show
        coast = load('coast');
        load worldlo
        
        figure('units','normalized','outerposition',[0 0 1 1]);
        
        axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
            'MapLonLimit',lonlim,'MLineLocation',60,...
            'PLineLocation',30,...
            'MLabelParallel','south')
        
        hold on
        
        h = displaym(POline);
        set(h,'color','k')
        
        map_data = NaN*ones(720,1440);
        
        pcolorm(lat,lon,map_data);
        framem('FEdgeColor','black','FLineWidth',1)
        mlabel('MLabelLocation',60,'FontSize',8)
        plabel('PLabelLocation',30,'FontSize',8)
        axis off
        axis tight
        
        fsize = 12; msize = 10; lw = 1;
        for i=1:size(Dataset_all,1)
            
            % To determine grades
            temp_abs = abs(diffR(i) - grades_diff);
            [~, colorIdx] = min(temp_abs); %index of closest value
            
            %     if diffR(i) - grades_diff(colorIdx) >= 0
            %         colorIdx = colorIdx;
            %     else
            %         colorIdx = colorIdx - 1;
            %     end
            
            h = plotm(double(Dataset_all{i,4}), double(Dataset_all{i,5}),...
                'ko','MarkerSize', msize,'LineWidth',lw);
            
            set(h,'MarkerEdgeColor',colorScheme(colorIdx,:),...
                'MarkerFaceColor',colorScheme(colorIdx,:))
            
        end
        
        hold off
        
        colormap(colorScheme)
%         caxis([0.7 1])
%         cbar = colorbar('Ticks',[0.7:0.02:1]);
        caxis([-0.3 0.3])
        cbar = colorbar('Ticks',[-0.3:0.1:0.3]);
        
        if strcmp(RES,'FINE') == 1
            ylabel (cbar,['R_{in situ - 25 km SM}',' - ','R_{in situ - 250 m SM}']);
            
        elseif strcmp(RES,'MED') == 1
            ylabel (cbar,['R_{in situ - 25 km SM}',' - ','R_{in situ - 1 km SM}']);
            
        end
        
        if isempty(VTYP) == 1
            title(['R_diff_',SM,'_',VI],'interpreter','none');
        else
            title(['R_diff_',SM,'_',VI,'_VTCI',VTYP],'interpreter','none');
        end
        
        set(gca,'fontsize',fsize);
        set(findall(gcf,'type','text'),'fontSize',fsize);
        
        if isempty(VTYP) ~= 1
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','R_diff_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','R_diff_',RES,'_',SM,'_',VI,DMTH,'_VTCI',VTYP,ITYP,'_',num2str(STEP)];
            end
        else
            if strcmp(DMTH,'_MEM') == 1
                fullPath = ['Results_figures/','R_diff_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,KTYP,'_',num2str(STEP)];
            else
                fullPath = ['Results_figures/','R_diff_',RES,'_',SM,'_',VI,DMTH,VTYP,ITYP,'_',num2str(STEP)];
            end
        end
        
        % saveas(gcf,fullPath,'fig');
        saveas(gcf,fullPath,'tif');
    end
    
    
    
    
%     close all
    
end


