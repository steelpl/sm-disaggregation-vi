% Scriped by : Seokhyeon Kim
% Date : 27-05-2016
% Matlab version : R2016a
% Objectives : TVDI development

%% GRID

clear; close all; clc

VI = 'EVI'; % 'NDVI' or 'EVI'

% TVDI type
VTYP = '_GRID'; % '_GRID', '_CC', '_ALL', []

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

fullPath ='LPRM_raw.mat';
% fullPath ='COM_raw.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
rngSM_max = max(sm_coarse(:)); rngSM_min = min(sm_coarse(:)); 

fullPath ='MODIS_lst_smoothn_simplest.mat';
% fullPath ='MODIS_lst_smoothn_simple.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = [VI, '_COA_smoothn_daily.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
rngVI_max = round(max(vi_coarse(:)),2); rngVI_min = round(min(vi_coarse(:)),2); 

warning('off','all')
VT = single(NaN*ones(101,233,4));
no_neigh_all = [];
for row = 1:101
    tic
    for col = 1:233
        if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10
            
            count = 0;
            err_count = 0;            
            no_neigh = 0;            
            while count == err_count
                try
                    [vi, minLST, maxLST] = fun_vi_MaxMin_LST(row,col,no_neigh, vi_coarse,lst_all,1); % 1 = all temp, 0 = temp> 273.15
                    [a_min, b_min, a_max, b_max] = fun_VTCI_boundary(vi, minLST, maxLST);      
                    
                    [maxSM, minSM] = fun_value_range(row,col,no_neigh, sm_coarse);                              
                    [maxVI, minVI] = fun_value_range(row,col,no_neigh, vi_coarse);                              
                    
                    if minSM >= round(0.1*rngSM_max,2) || maxSM <= round(0.9*rngSM_max,2) ||...
                            round(minVI,2) >= 0.10 || round(maxVI,2) <= 0.90
                        
                        err_count = err_count + 1;
                        no_neigh = no_neigh + 1; % Increasing size of neighbour                        
                    end

                catch MyErr
                    err_count = err_count + 1;
                    no_neigh = no_neigh + 1; % Increasing size of neighbour
                end
                count = count + 1;
            
            end            
            
%             vi_dummy = 0:0.1:1;
%             minLST_hat = a_min+b_min*vi_dummy;
%             maxLST_hat = a_max+b_max*vi_dummy;
%             
%             plot(vi, minLST, 'bo')
%             hold on
%             plot(vi_dummy, minLST_hat, 'b-');
%             
%             plot(vi, maxLST, 'ro')
%             plot(vi_dummy, maxLST_hat, 'r-');
%             plot([0,1],[273.15,273.15], 'g-');
%             hold off
%             
%             xlim([0,1]); ylim([200,320]);
%             
%             title(num2str(no_neigh));
%             
%             close all
            
            VT(row, col, :) =[a_min, b_min, a_max, b_max];
            no_neigh_all = [no_neigh_all;no_neigh];
            disp(['Row_',num2str(row),'  ', 'Col_',num2str(col),'  ', 'No Neigh: ', num2str(no_neigh)]);
            
            %             tempData = [vi_temp,lst_temp];
            %             [any_nan_rows, ~] = find(isnan(tempData));
            %             tempData(any_nan_rows,:) = [];
            %
            %             x = tempData(:,1); y = tempData(:,2);
            %             k = boundary(double(x),double(y),0);
            %
            %             figure; plot(x, y, 'k+');
            %             hold on
            %             plot(x(k),y(k));
            %             hold off
            %
            %             close all
            
            
            
            
        end
    end
    toc
end

save_filename = ['VmaxTminT_',VI,VTYP,'_simplest.mat'];
save(save_filename,'VT','-v7.3');

% Calculate coarse TVDI / VTCI
load(['VmaxTminT_',VI,VTYP,'_simplest.mat']);
% tvdi = single(NaN*ones(101,233,1248));
vtci = single(NaN*ones(101,233,1248));
for row  = 1:101
    tic
    for col = 1:233
        if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10 
            
            tempValue_all = NaN*ones(size(vi_coarse,3),1);
            for dateIdx = 1:size(vi_coarse,3)
                
                tempVi = vi_coarse(row,col,dateIdx);
                tempLst = lst_all(row,col,dateIdx);
                
                if isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                    
                    tempCoeff = VT(row,col,:); tempCoeff = tempCoeff(:);
                    
                    minTemp = tempCoeff(1,1) + tempCoeff(2,1)*tempVi;
                    maxTemp = tempCoeff(3,1) + tempCoeff(4,1)*tempVi;
                    
                    %                 tempValue = (tempLst - minTemp)/(maxTemp - minTemp);
                    %                 tvdi(row,col,dateIdx) = tempValue;
                    
                    tempValue = (maxTemp - tempLst)/(maxTemp - minTemp);
                    tempValue_all(dateIdx,1) = tempValue;
                end
                
            end
            
            vtci(row,col,:) = tempValue_all;
        end
    end
    toc
end

% tvdi(tvdi>1) = 1; tvdi(tvdi<0) = 0;
% save_filename = ['TVDI_',VI,VTYP,'_COA','.mat'];
% save(save_filename,'tvdi','-v7.3');

vtci(vtci>1) = 1; vtci(vtci<0) = 0;
save_filename = ['VTCI_',VI,VTYP,'_COA','_simplest.mat'];
save(save_filename,'vtci','-v7.3');

% %% Climate classification
%
% clear; close all; clc
%
% % MODIS VI
% VI = 'NDVI'; % 'NDVI' or 'EVI'
%
% % TVDI type
% VTYP = '_CC'; % % '_GRID', '_CC', '_ALL', []
%
% % SM Type
% STYP = '_fill'; % '_fill';
%
% if strcmp(STYP,'_fill') == 1
%     '.mat' = [STYP,'.mat'];
% else
%     '.mat' = '.mat';
% end
%
% % Loading datasets
% load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);
%
% [CC, ~] = geotiffread('wcs_25.tiff'); CC = double(CC(163:263,221:453));
% CC(CC == 0) = NaN;
% 
% A = 1:3; % 1 : tropical
% B = 4:7; % 2 : arid
% C = 8:16; % 3 : temperate
% D = 17:32; % 4 : cold & 5: polar
% % D = 17:28; % 4 : cold
% % E = 29:30;% 5 : polar
% 
% CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
% CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
% % CC(ismember(CC, E)) = 105;
% 
% CC = CC - 100; CC(CC < 0) = NaN; CC_vector = CC(:);
% no_CC  =unique(CC(:)); no_CC (isnan(no_CC) == 1) =[];
% 
% CC_fill = round(smoothn(CC)); % CC_fill(coastline_map ~= 1) =NaN;
%
% % if strcmp(STYP,'_fill') == 1
%     fullPath = 'ERA_st_fill.mat';
% % else
% %     fullPath = 'ERA_st.mat';
% % end
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);
% lst_all = reshape(lst_all,[],1248);
%
% fullPath = [VI, '_COA_daily.mat'];
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
% vi_all = reshape(vi_coarse,[],1248);
%
% deltaVI = 0.1;
% VT = single(NaN*ones(101,233,4));
% for cc = 1:size(no_CC,1)
%     ccIdx = find(cc == CC_vector);
%     vi_temp = vi_all(ccIdx,:); vi_temp = vi_temp(:);
%     lst_temp = lst_all(ccIdx,:); lst_temp = lst_temp(:);
%
%     tempVT = [];
%     minvi = min(vi_temp); maxvi = max(vi_temp); deltaVI = (maxvi - minvi)/10;
%     for dvi = minvi:deltaVI:maxvi
%         tempIdx = find(vi_temp >= dvi & vi_temp < (dvi+deltaVI));
%         tempLst = lst_temp(tempIdx);
%
%         if isempty(tempLst) == 1
%             minLst = NaN; maxLst = NaN;
%         else
%             minLst = min(tempLst); maxLst = max(tempLst);
%         end
%
%         tempVT = [tempVT; dvi, dvi+deltaVI, minLst, maxLst];
%
%     end
%
%     [any_nan_rows, ~] = find(isnan(tempVT));
%     tempVT(any_nan_rows,:) = [];
%
%     vi = (tempVT(:,1)+tempVT(:,2))/2;
%     minLST = tempVT(:,3); minLST = smooth(minLST,0.1,'rlowess');
%     maxLST = tempVT(:,4); maxLST = smooth(maxLST,0.1,'rlowess');
%
%     mdl = fitlm(vi,minLST);
%     a_min  = table2array(mdl.Coefficients(1,1));
%     b_min = table2array(mdl.Coefficients(2,1));
%     minLST_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*vi;
%     %             deltaLST = minLST_hat - minLST;
%     %             [tempValue, ~] = max(deltaLST);
%     %             if tempValue > 0
%     %                 a_min  = table2array(mdl.Coefficients(1,1)) - tempValue;
%     %             end
%     %             b_min = table2array(mdl.Coefficients(2,1));
%
%     mdl = fitlm(vi,maxLST);
%     a_max  = table2array(mdl.Coefficients(1,1));
%     b_max = table2array(mdl.Coefficients(2,1));
%     maxLST_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*vi;
%     %             deltaLST = maxLST_hat - maxLST;
%     %             [tempValue, ~] = min(deltaLST);
%     %             if tempValue < 0
%     %                 a_max  = table2array(mdl.Coefficients(1,1)) - tempValue;
%     %             end
%     %             b_max = table2array(mdl.Coefficients(2,1));
%
%     figure;
%     plot(vi_temp,lst_temp, 'k+')
%     hold on
%     plot(vi, minLST, 'bo')
%     plot(vi, minLST_hat, 'b-');
%
%     plot(vi, maxLST, 'ro')
%     plot(vi, maxLST_hat, 'r-');
%     hold off
%
%     xlim([0,1]);
%
%     close all
%
%     tempCoeff = [a_min, b_min, a_max, b_max];
%
% %     VT = tempCoeff;
% %
% %     save_filename = ['VmaxTminT_',VI,VTYP,'_',num2str(cc),'.mat'];
% %     save(save_filename,'VT','-v7.3');
%
% end
%
% load(['VmaxTminT_',VI,VTYP,'_1','.mat']); VT1 = VT;
% load(['VmaxTminT_',VI,VTYP,'_2','.mat']); VT2 = VT;
% load(['VmaxTminT_',VI,VTYP,'_3','.mat']); VT3 = VT;
% load(['VmaxTminT_',VI,VTYP,'_4','.mat']); VT4 = VT;
%
% tvdi = single(NaN*ones(101,233,1248));
% for dateIdx = 1:size(vi_coarse,3)
%     tic
%     disp([num2str(dateIdx),' / ', num2str(size(vi_coarse,3))]);
%     for row  = 1:101
%         for col = 1:233
%
%             CC_pt = CC_fill(row,col);
%             tempVi = vi_coarse(row,col,dateIdx);
%             tempLst = ERA_st(row,col,dateIdx);
%
%             if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
%                     isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1 &&  isnan(CC_pt) ~= 1
%
%                 eval(['VT =','[','VT', num2str(CC_pt),'];']);
%
%                 tempCoeff = VT(:);
%
%                 minTemp = tempCoeff(1,1) + tempCoeff(2,1)*tempVi;
%                 maxTemp = tempCoeff(3,1) + tempCoeff(4,1)*tempVi;
%
%                 tvdi(row,col,dateIdx) = (tempLst - minTemp)/(maxTemp - minTemp);
%
%             end
%         end
%     end
%     toc
% end
%
% tvdi(tvdi>1) = 1; tvdi(tvdi<0) = 0;
%
%  save_filename = ['TVDI_',VI,VTYP,'_COA','.mat'];
%  save(save_filename,'tvdi','-v7.3');
%
%
%
% %% INT
%
% clear; close all; clc
%
% no_neigh = 1;
% % MODIS VI
% VI = 'NDVI'; % 'NDVI' or 'EVI'
%
% % TVDI type
% VTYP = '_INT'; % '_GRID', '_CC', '_ALL', []
%
% % SM Type
% STYP = []; % '_fill';
%
% if strcmp(STYP,'_fill') == 1
%     '.mat' = [STYP,'.mat'];
% else
%     '.mat' = '.mat';
% end
%
% % Loading datasets
% load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);
%
% % if strcmp(STYP,'_fill') == 1
%     fullPath = 'ERA_st_fill.mat';
% % else
% %     fullPath = 'ERA_st.mat';
% % end
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);
%
% fullPath = [VI, '_COA_daily.mat'];
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
%
% deltaVI = 0.1;
% VT = single(NaN*ones(101,233,30));
% for row = 1:101
%     tic
%     for col = 1:233
%         if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
%                 tc(row, col) < 10 && wf(row, col) < 10
%
%             row_start = row - no_neigh; row_start(row_start<1) = 1;
%             row_end = row + no_neigh; row_end(row_end>101) = 101;
%
%             col_start = col - no_neigh; col_start(col_start<1) = 1;
%             col_end = col + no_neigh; col_end(col_end>233) = 233;
%
%             vi_temp = vi_coarse(row_start:row_end,col_start:col_end,:); vi_temp = vi_temp(:);
%             lst_temp = lst_all(row_start:row_end,col_start:col_end,:); lst_temp = lst_temp(:);
%
%             % Linear regression for U/L boundary
%             tempVT = [];
%             for dvi = 0:deltaVI:1-deltaVI
%                 tempIdx = find(vi_temp >= dvi & vi_temp < (dvi+deltaVI));
%                 tempLst = lst_temp(tempIdx);
%
%                 if isempty(tempLst) == 1
%                     minLst = NaN; maxLst = NaN;
%
%                 else
%                     minLst = min(tempLst); maxLst = max(tempLst);
%
%                 end
%
%                 tempVT = [tempVT; dvi, dvi+deltaVI, minLst, maxLst];
%
%             end
%
%             vi = (tempVT(:,1)+tempVT(:,2))/2;
%             minLST = tempVT(:,3);
%             maxLST = tempVT(:,4);
%
%             VT(row, col, :) = [vi;minLST;maxLST];
%
%         end
%     end
%     toc
% end
%
% save_filename = ['VmaxTminT_',VI,VTYP,'.mat'];
% save(save_filename,'VT','-v7.3');
%
% % Calculate coarse TVDI
% load(['VmaxTminT_',VI,VTYP,'.mat']);
% tvdi = single(NaN*ones(101,233,1248));
% for dateIdx = 1:size(vi_coarse,3)
%     tic
%     disp([num2str(dateIdx),' / ', num2str(size(vi_coarse,3))]);
%     for row  = 1:101
%         for col = 1:233
%
%             tempVi = vi_coarse(row,col,dateIdx);
%             tempLst = lst_all(row,col,dateIdx);
%
%             tempVT = VT(row,col,:); tempVT = tempVT(:); tempVT = reshape(tempVT,[],3);
%             [any_nan_rows, ~] = find(isnan(tempVT));
%             tempVT(any_nan_rows,:) = [];
%
%             if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
%                     tc(row, col) < 10 && wf(row, col) < 10 &&...
%                     isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1 && size(tempVT,1) >=2
%
%                 vi = tempVT(:,1); minLST = tempVT(:,2); maxLST = tempVT(:,3);
%                 minTemp = interp1(vi,minLST,tempVi,'linear','extrap');
%                 maxTemp = interp1(vi,maxLST,tempVi,'linear','extrap');
%
%                 tempValue = (tempLst - minTemp)/(maxTemp - minTemp);
%
%                 tvdi(row,col,dateIdx) = tempValue;
%
%             end
%         end
%     end
%     toc
% end
%
% tvdi(tvdi>1) = 1; tvdi(tvdi<0) = 0;
%
% save_filename = ['TVDI_',VI,VTYP,'_COA','.mat'];
% save(save_filename,'tvdi','-v7.3');
%
%
%
%
%  %% ALL
%
% clear; close all; clc
%
% % MODIS VI
% VI = 'NDVI'; % 'NDVI' or 'EVI'
%
% % TVDI type
% VTYP = '_ALL'; % '_GRID', '_CC', '_ALL', []
%
% % SM Type
% STYP = '_fill'; % '_fill';
%
% if strcmp(STYP,'_fill') == 1
%     '.mat' = [STYP,'.mat'];
% else
%     '.mat' = '.mat';
% end
% 
% % Loading datasets
% load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);
% 
% % if strcmp(STYP,'_fill') == 1
%     fullPath = 'ERA_st_fill.mat';
% % else
% %     fullPath = 'ERA_st.mat';
% % end
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['lst_all = ',var_name,';']); eval(['clear ',var_name,';']);
% lst_temp = lst_all(:);
% 
% fullPath = [VI, '_COA_daily.mat'];
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
% vi_temp = vi_coarse(:);
% 
% deltaVI = 0.1;
% tempVT = [];
% for dvi = 0:deltaVI:1-deltaVI
%     tempIdx = find(vi_temp >= dvi & vi_temp < (dvi+deltaVI));
%     tempLst = lst_temp(tempIdx);
% 
%     if isempty(tempLst) == 1
%         minLst = NaN; maxLst = NaN;
% 
%     else
%         minLst = min(tempLst); maxLst = max(tempLst);
% 
%     end
% 
%     tempVT = [tempVT; dvi, dvi+deltaVI, minLst, maxLst];
% 
% end
% 
% vi = (tempVT(:,1)+tempVT(:,2))/2;
% minLST = tempVT(:,3);
% maxLST = tempVT(:,4);
% 
% mdl = fitlm(vi,minLST);
% minLST_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*vi;
% deltaLST = minLST_hat - minLST;
% [tempValue, ~] = max(deltaLST);
% if tempValue > 0
%     a_min  = table2array(mdl.Coefficients(1,1)) - tempValue;
% end
% b_min = table2array(mdl.Coefficients(2,1));
% 
% mdl = fitlm(vi,maxLST);
% maxLST_hat = table2array(mdl.Coefficients(1,1))+table2array(mdl.Coefficients(2,1))*vi;
% deltaLST = maxLST_hat - maxLST;
% [tempValue, ~] = min(deltaLST);
% if tempValue < 0
%     a_max  = table2array(mdl.Coefficients(1,1)) - tempValue;
% end
% b_max = table2array(mdl.Coefficients(2,1));
% 
% VT = [a_min, b_min, a_max, b_max];
% 
% save_filename = ['VmaxTminT_',VI,VTYP,'.mat'];
% save(save_filename,'VT','-v7.3');
% 
% % Calculate coarse TVDI
% load(['VmaxTminT_',VI,VTYP,'.mat']);
% tvdi = single(NaN*ones(101,233,1248));
% for dateIdx = 1:size(vi_coarse,3)
%     tic
%     disp([num2str(dateIdx),' / ', num2str(size(vi_coarse,3))]);
%     for row  = 1:101
%         for col = 1:233
% 
%             tempVi = vi_coarse(row,col,dateIdx);
%             tempLst = lst_all(row,col,dateIdx);
% 
%             if coastline_map(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
%                     tc(row, col) < 10 && wf(row, col) < 10 &&...
%                     isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
% 
%                 tempCoeff = VT(:);
% 
%                 minTemp = tempCoeff(1,1) + tempCoeff(2,1)*tempVi;
%                 maxTemp = tempCoeff(3,1) + tempCoeff(4,1)*tempVi;
% 
%                 tempValue = (tempLst - minTemp)/(maxTemp - minTemp);
% 
%                 tvdi(row,col,dateIdx) = tempValue;
% 
%             end
%         end
%     end
%     toc
% end
% 
% tvdi(tvdi>1) = 1; tvdi(tvdi<0) = 0;
% 
% save_filename = ['TVDI_',VI,VTYP,'_COA','.mat'];
% save(save_filename,'tvdi','-v7.3');