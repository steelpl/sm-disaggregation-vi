function fun_disagg_SM_TVDI(RES,SM,VI,DMTH,VTYP,ITYP,STYP,KTYP,...
    indices,all_stn_inform,...
    outputFolder,min_obs,...
    startDate_pro,endDate_pro)

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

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

% Start and end date of satellite data and generate datenumber
startDate_pro_idx = find(startDate_pro == date_list_selected(:,1));
endDate_pro_idx = find(endDate_pro == date_list_selected(:,1));

data_datenum =[];
for i = startDate_pro_idx:endDate_pro_idx
    DateString = [num2str(date_list_selected(i,1)), '013000']; % Descending
    tempDN = datenum(DateString,'yyyymmddHHMMSS');
    data_datenum =[data_datenum;tempDN];
    
end

% 'station_list_details' : Information of all in-situ stations
% Starion name, Lat, Lon, Elevation, Depth, Row, Colum, st1_dateNum,st1_stn,sm1_dateNum,sm1_stn
%       1        2    3       4        5     6     7        8          9        10        11

% Load data of sub-stations
no_substns = length(indices);
empty_substn = [];
for sub_stn=1:no_substns
    
    stnidx = indices(sub_stn,1);
    stn_name = all_stn_inform{stnidx,1};
    
    eval(['sm_Fullfilename =''','INSU_SM/', stn_name,'.mat',''';']);
    load(sm_Fullfilename);
    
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
    
    filePath = [VI,'_TVDI',VTYP,'_',RES,'_daily',STYP,...
        '/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
    file_exist_input = exist(filePath, 'file');
    
    filePath = [outputFolder,'/', 'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
    file_exist_output = exist(filePath, 'file');
    
    tc_stn = tc(ROW_stn, COL_stn);
    wf_stn = wf(ROW_stn, COL_stn);
    coastline_map_stn = coastline_map(ROW_stn, COL_stn);
    
    if file_exist_input == 0 || file_exist_output == 2 ||...
            tc_stn >10 || wf_stn > 0 || coastline_map_stn ~= 1
        return
    end    
    
    stn_ele = all_stn_inform{stnidx,4};
    stn_dth = all_stn_inform{stnidx,5};    
    
    % Combine loaded data
    stn_inform(sub_stn, 1:13) = [{stn_name},... % 1
        stn_lat, stn_lon, ROW_stn,COL_stn,row_stn,col_stn,... % 2 - 7
        rowStart_region,colStart_region,i_stn,j_stn,stn_ele, stn_dth];  % 8 - 13    
    
    fullPath = ['Results_datasets\R_',SM,'_',VI,'_TVDI',VTYP,'_smooth',endName]; % Loading Rs with windows
    load(fullPath); var_name = whos('-file',fullPath);
    var_name = var_name.name; eval(['R = ',var_name,';']); eval(['clear ',var_name,';']);
    
    load(['Results_datasets\K_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName])
    k = K(ROW_stn,COL_stn);
    R_stn = R(ROW_stn,COL_stn,:); R_stn = R_stn(:); 
    if isnan(k) ~= 1
        RatK = R_stn(k,1);
    else
        RatK = NaN;
    end
            
    stn_inform{sub_stn, 14} = RatK;
    
    nr_non_nans = ~isnan(VAR.SOILM(:,1));
    nr_non_nans = sum(nr_non_nans,1);
    if nr_non_nans >= min_obs && isnan(k) ~= 1
        % RS SM - coarse
        if strcmp(STYP,'_fill') == 1
            fullPath = [SM, '_raw_fill.mat'];
        else
            fullPath = [SM, '_raw.mat'];
        end
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
        sm_coarse = sm_coarse(ROW_stn,COL_stn,:); sm_coarse = sm_coarse(:);
        
        % MODIS VI based TVDI 
        fullPath = [VI,'_TVDI',VTYP,'_',RES,'_daily',STYP,...
            '/ROW_', num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['TVDI = ',var_name,';']); eval(['clear ',var_name,';']);
        
        % Disaggregation
        load(['Results_datasets\LP_',SM,'_',VI,'_TVDI',VTYP,KTYP,endName]); % 'LP' Loading linear parameter
        LP_stn = LP(ROW_stn,COL_stn,:);
        LP_stn=LP_stn(:);
%         LP_stn=nanmean(LP_stn(:));
        
        theIdx = [];
        if sub_stn > 1
            rowAll = cell2mat(stn_inform(1:sub_stn-1, 6));
            colAll = cell2mat(stn_inform(1:sub_stn-1, 7));
            theIdx = find(row_stn == rowAll & col_stn == colAll);
            if isempty(theIdx) ~= 1; theIdx = theIdx(1,1); end
        end
        
        if isempty(theIdx) == 1
            t = 1;
            sm_fine = single(NaN*ones(noCells,noCells,size(data_datenum,1)+k));
            for com_date = startDate_pro_idx-k:endDate_pro_idx
                tic
                tempvtci = TVDI(:,:,com_date);                
                if strcmp(DMTH,'_PRO') == 1
                    
                    temp_sm_fine =  single(NaN*ones(noCells,noCells)); % interpolated vi
                    for row = 1:noCells
                        for col = 1:noCells
                            tempValue =...
                                p*sm_coarse(com_date,1)*tempvtci(row,col)/nansum(tempvtci(:));
                            
                            temp_sm_fine(row,col) = tempValue;
                        end
                    end
                    
                    maxSM = max(temp_sm_fine(:)); minSM = min(temp_sm_fine(:));
                    if strcmp(ITYP,'_INV') == 1
                        
                        if RatK >= 0
                            temp_sm_fine = (temp_sm_fine - minSM)./(maxSM - minSM);% Scaling  0 to 1
                        else
                            temp_sm_fine = (maxSM - temp_sm_fine)./(maxSM - minSM);% Scaling  1 to 0
                        end
                        
                    elseif isempty(ITYP) == 1
                        temp_sm_fine = (temp_sm_fine - minSM)./(maxSM - minSM);% Scaling  0 to 1
                        
                    end
                    
                    for row = 1:noCells
                        for col = 1:noCells
                            sm_fine(row,col,t) =...
                                p*temp_sm_fine(row,col)/nansum(temp_sm_fine(:))*sm_coarse(com_date,1);
                        end
                    end         
                    
                else % if strcmp(DMTH,'_PRO') ~= 1
                    
                    if t <= k && isnan(sm_coarse(com_date,1)) ~= 1 % for warming-up period
                        temp_sm_fine =  single(NaN*ones(noCells,noCells)); % interpolated vi
                        for row = 1:noCells
                            for col = 1:noCells
                                tempValue =...
                                    p*sm_coarse(com_date,1)*tempvtci(row,col)/nansum(tempvtci(:));
                                
                                temp_sm_fine(row,col) = tempValue;
                            end
                        end
                        
                        maxSM = max(temp_sm_fine(:)); minSM = min(temp_sm_fine(:));
                        if strcmp(ITYP,'_INV') == 1
                            
                            if RatK >= 0
                                temp_sm_fine = (temp_sm_fine - minSM)./(maxSM - minSM);% Scaling  0 to 1
                            else
                                temp_sm_fine = (maxSM - temp_sm_fine)./(maxSM - minSM);% Scaling  1 to 0
                            end
                            
                        elseif isempty(ITYP) == 1
                            temp_sm_fine = (temp_sm_fine - minSM)./(maxSM - minSM);% Scaling  0 to 1
                            
                        end
                        
                        for row = 1:noCells
                            for col = 1:noCells
                                sm_fine(row,col,t) =...
                                    p*temp_sm_fine(row,col)/nansum(temp_sm_fine(:))*sm_coarse(com_date,1);
                            end
                        end
                        
                    elseif t > k  && isnan(sm_coarse(com_date,1)) ~= 1 % after warming-up period
                        temp_sm_fine =  single(NaN*ones(noCells,noCells)); % interpolated vi
                        for row = 1:noCells
                            for col = 1:noCells
                                tempSM = sm_fine(row,col,t-k:t-1); tempSM = tempSM(:);
                                noObs = ~isnan(tempSM); noObs = sum(noObs);
                                if noObs >= 2
                                    tempValue = (LP_stn(t-k,1)*tempvtci(row,col))*noObs - nansum(tempSM);
                                    %  tempValue = (LP_stn*tempvtci(row,col))*noObs - nansum(tempSM);
                                else
                                    tempValue =...
                                        p*sm_coarse(com_date,1)*tempvtci(row,col)/nansum(tempvtci(:));
                                    
                                end
                                temp_sm_fine(row,col) = tempValue;
                            end
                        end
                        
                        maxSM = max(temp_sm_fine(:)); minSM = min(temp_sm_fine(:));
                        if strcmp(ITYP,'_INV') == 1
                            
                            if RatK >= 0
                                temp_sm_fine = (temp_sm_fine - minSM)./(maxSM - minSM);% Scaling  0 to 1
                            else
                                temp_sm_fine = (maxSM - temp_sm_fine)./(maxSM - minSM);% Scaling  1 to 0
                            end
                            
                        elseif isempty(ITYP) == 1
                            temp_sm_fine = (temp_sm_fine - minSM)./(maxSM - minSM);% Scaling  0 to 1
                            
                        end
                        
                        for row = 1:noCells
                            for col = 1:noCells
                                sm_fine(row,col,t) =...
                                    p*temp_sm_fine(row,col)/nansum(temp_sm_fine(:))*sm_coarse(com_date,1);
                            end
                        end
                    end
                end
                t = t+1;
                toc
            end
            
            sm_coarse_pt = sm_coarse(:); sm_coarse_pt(1:startDate_pro_idx-1,:)= [];
            sm_fine_pt = sm_fine(i_stn,j_stn,:); sm_fine_pt = sm_fine_pt(:); sm_fine_pt(1:k,:)=[];
            sm_fine_all = sm_fine; sm_fine_all(:,:,1:k)=[];
            if strcmp(SM,'LPRM') == 1
                sm_coarse_pt = sm_coarse_pt/100;
                sm_fine_pt = sm_fine_pt/100;
                sm_fine_all = sm_fine_all/100;
            end            
            
            [Rc, ~] = corrcoef(sm_coarse_pt,VAR.SOILM, 'rows', 'pairwise'); Rc=Rc(2,1);
            [Rf, ~] = corrcoef(sm_fine_pt,VAR.SOILM, 'rows', 'pairwise'); Rf=Rf(2,1);
            
            stn_inform{sub_stn, 15} = Rc;
            stn_inform{sub_stn, 16} = Rf;
            
            tempDataset = [VAR.TIME_SM,... % 1
                VAR.SOILM,sm_coarse_pt,sm_fine_pt]; % 2,3,4
            %         [any_nan_rows, c] = find(isnan(tempDataset));
            %         tempDataset(any_nan_rows,2:end) = NaN;
            
            stn_inform{sub_stn, 17} = tempDataset;
            stn_inform{sub_stn, 18} = sm_fine_all;            
            
            if isnan(Rf) == 1
                empty_substn = [empty_substn;sub_stn];
            end
                
            
        elseif isempty(theIdx) ~= 1
            tempDataset = stn_inform{theIdx, 17};
            
            sm_coarse_pt = tempDataset(:,3);
            sm_fine_pt = tempDataset(:,4);
            sm_fine_all = stn_inform{theIdx, 18};
            
            [Rc, ~] = corrcoef(sm_coarse_pt,VAR.SOILM, 'rows', 'pairwise'); Rc=Rc(2,1);
            [Rf, ~] = corrcoef(sm_fine_pt,VAR.SOILM, 'rows', 'pairwise'); Rf=Rf(2,1);
            
            stn_inform{sub_stn, 15} = Rc;
            stn_inform{sub_stn, 16} = Rf;
            
            tempDataset = [VAR.TIME_SM,... % 1
                VAR.SOILM,sm_coarse_pt,sm_fine_pt]; % 2,3,4
            %         [any_nan_rows, c] = find(isnan(tempDataset));
            %         tempDataset(any_nan_rows,2:end) = NaN;
            
            stn_inform{sub_stn, 17} = tempDataset;
            stn_inform{sub_stn, 18} = sm_fine_all;
            
            if isnan(Rf) == 1
                empty_substn = [empty_substn;sub_stn];
            end
            
        end        
        
%         figure; plot(sm_coarse_pt,'k+');
%         hold on
%         plot(sm_fine_pt,'rd')
%         plot(VAR.SOILM,'bs')
%         hold off
        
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