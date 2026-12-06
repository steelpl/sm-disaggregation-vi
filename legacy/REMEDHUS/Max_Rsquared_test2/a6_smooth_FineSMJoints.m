clear; close all; clc;

RES = 'FINE'; % Spatial resolution 'MED' or 'FINE'

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'MED') == 1
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1
    cellSizeTobe = 0.01; % in degree
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries

load(['SM_',RES,'_daily_ORI.mat']);
sm_disaggregated = sm_fine_ORI;

a = 41.00; b = 41.75; % latitude limits
c = -5.75; d = -5.00; % longitude limits

ROW_start = (90-b)/cellSizeCoarse+1; ROW_end = (90-a)/cellSizeCoarse;
COL_start = (180+c)/cellSizeCoarse+1; COL_end = (180+d)/cellSizeCoarse;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(ROW_start:ROW_end, COL_start:COL_end);
tc_dis =  imresize(tc, cellSizeRatio, 'nearest');
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(ROW_start:ROW_end, COL_start:COL_end);
wf_dis =  imresize(wf, cellSizeRatio, 'nearest');

for i = 1:size(sm_disaggregated,3)
    temp_sm = sm_disaggregated(:,:,i);
    temp_sm(tc_dis > 10 | wf_dis > 10) = NaN;
    
    % Smoothing joints
    temp_sm_filtered = temp_sm;  
%     temp_sm_filtered = resizem(temp_sm,2,'bilinear');
%     temp_sm_filtered = resizem(temp_sm_filtered,size(temp_sm),'bilinear');
%     temp_sm_filtered = imresize(temp_sm_filtered,size(temp_sm));
    for row = 1:size(sm_disaggregated,1)
        for col = 1:size(sm_disaggregated,2)
            if row > 1 && row < size(sm_disaggregated,1) &&...
                    col > 1 && col < size(sm_disaggregated,2)                
                if mod(row,noCells) == 0 || mod(row,noCells) == 1 ||...
                        mod(col,noCells) == 0 || mod(col,noCells) == 1
                    r_start = row - 1; r_start(r_start<1) = 1;
                    r_end = row +1; r_end(r_end>size(sm_disaggregated,1)) = size(sm_disaggregated,1);
                    
                    c_start = col - 1; c_start(c_start<1) = 1;
                    c_end = col +1; c_end(c_end>size(sm_disaggregated,2)) = size(sm_disaggregated,2);
                    
                    sm_box = temp_sm(r_start:r_end, c_start:c_end);
                    temp_sm_filtered(row,col) = nanmean(sm_box(:));
                    
                end                
            end            
        end
    end
            
    % Test plotting
%     cbr = cbrewer('div', 'RdYlBu', 20);
%     subplot(1,2,1)
%     imagesc(temp_sm)
%     colormap(cbr)
%     title('Original')
%     
%     subplot(1,2,2)
%     imagesc(temp_sm_filtered)
%     colormap(cbr)
%     title('Smoothen Joints')   
    
    
    sm_fine_JFL(:,:,i) = temp_sm_filtered;
    
    
end

save_filename = ['SM_',RES,'_daily_JFL.mat']; % Guided filtering with 'nearest'
save(save_filename,'sm_fine_JFL','-v7.3');