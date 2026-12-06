function fun_disagg_SM_VTCI_ClearDay(RES,SM,VI,VTYP,...
    indices,all_stn_inform, outputFolder,min_obs, startDate_pro,endDate_pro,k,thR)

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

    filePath = [VI,'_VTCI',VTYP,'_',RES,'_daily_ClearDay',...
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
        
        stn_inform{sub_stn, 14} = NaN;
        
        % MODIS VI based VTCI at fine spatial scale
        fullPath = [VI,'_VTCI',VTYP,'_',RES,'_daily_ClearDay',...
            '/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vtci_fine = ',var_name,';']); eval(['clear ',var_name,';']);        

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
                
                noData_Rate = sum(~isnan(tempvtci(:)));
                noData_Rate = noData_Rate/625*100;
                
                if noData_Rate>= thR
                    
                    noObs = sum(~isnan(tempvtci(:)));
                    sm_fine(:,:,t) = (noObs*sm_coarse_stn(com_date,1)/nansum(tempvtci(:))).*tempvtci;
                    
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
            stn_inform{sub_stn, 20} = NaN;                        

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
            stn_inform{sub_stn, 20} = NaN;                        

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