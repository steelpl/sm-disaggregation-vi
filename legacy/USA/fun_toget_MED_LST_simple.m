function fun_toget_MED_LST_simple(i,RES,...
    inputLST, outputFolder,non_completed,LPRM_lst)

min_obs = 100;
warning('off','all')

fileName = non_completed{i, 1};

formatSpec = '%s %d %s %s';
Details = textscan(fileName, formatSpec,'Delimiter', '_');
Row_stn = Details{1, 2};
Col_stn = char(Details{1,4});
formatSpec = '%d %s';
Col_stn = textscan(Col_stn, formatSpec,'Delimiter', '.');
Col_stn = Col_stn{1, 1};

cellSizeCoarse = 0.25; % in degree

if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
    cellSizeFine = 0.002604344781574; % in degree
elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
    cellSizeFine = 0.01; % in degree
end

cellSizeRatio =cellSizeCoarse/cellSizeFine;
noCells = round(cellSizeRatio);

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);
allMonths = date_list_selected(:,5);

% Reading fine VI at grid where the station is
filePath = [inputLST,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
file_exist_input = exist(filePath, 'file');

filePath = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
file_exist_output = exist(filePath, 'file');

if file_exist_input ~= 2 || file_exist_output == 2
    return
end

LPRM_lst_stn = single(NaN*ones(3, 3,1248));
lst_mosasic = single(NaN*ones(noCells*3, noCells*3,1248));
r = 1;
for Row = Row_stn-1:Row_stn+1
    c = 1;
    for Col = Col_stn-1:Col_stn+1
        filePath = [inputLST,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
        file_exist_input = exist(filePath, 'file');
        
        if file_exist_input == 2
%             disp(['ROW_',num2str(Row),'_COL_',num2str(Col),'.mat']);
            load(filePath); %'lst' at the grid
            
            for dateIdx = 1:size(date_list_selected,1)
                
                lst_daily = lst_combined(:,:,dateIdx);
                try % To remove outliers which is out of 95% confidence level
                    [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); 
                    lst_daily = reshape(lst_daily,noCells,noCells);                    
                catch                    
                end
                
                lst_mosasic((r-1)*noCells+1:r*noCells,...
                    (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
                
                tempLPRM_lst = single(NaN);
                try
                    tempLPRM_lst = LPRM_lst(Row,Col,dateIdx);                     
                catch
                end                
                LPRM_lst_stn(r, c, dateIdx) = tempLPRM_lst;
                
            end
            
        end
        c = c+1;
    end
    r = r+1;
end

% % STEP_1: Filling by linear resgession with nearest neighbour
% tic
% lst_filled_step1 = lst_mosasic;
% 
% filePath = ['LST_MED_neigh_filled_daily','/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist = exist(filePath, 'file');
% 
% if file_exist == 2
%     load(filePath) % 'lst_neigh_filled'
%     lst_filled_step1(noCells+1:noCells*2,noCells+1:noCells*2,:) = lst_neigh_filled;
%     
% else
%     
%     for dateIdx = 1:size(date_list_selected,1)
%         tic
%         
%         disp(['R',num2str(Row_stn),'_C',num2str(Col_stn),...
%             '_STEP_01 :',num2str(date_list_selected(dateIdx,1))]);
%         
%         lst_daily = lst_mosasic(:,:,dateIdx);
%         lst_filled_step1_daily = lst_daily;
%         for row = noCells+1:noCells*2 % 26 to 50
%             for col = noCells+1:noCells*2 % 26 to 50
%                 
%                 allNeigh_onTheday_max = lst_mosasic(row-noCells:row+noCells,...
%                     col-noCells:col+noCells,dateIdx);
%                 if isnan(lst_daily(row,col)) == 1 && sum(~isnan(allNeigh_onTheday_max(:))) > 0
%                     no_neigh = 0; % Starting boundary
%                     allNeigh_onTheday = NaN;
%                     while sum(~isnan(allNeigh_onTheday(:))) < 1
%                         
%                         no_neigh = no_neigh + 1;
%                         
%                         row_start = row - no_neigh; row_end = row + no_neigh;
%                         col_start = col - no_neigh; col_end = col + no_neigh;
%                         
%                         allNeigh_onTheday = lst_mosasic(row_start:row_end, col_start:col_end,dateIdx);
%                         
%                     end
%                     
%                     allNeigh = lst_mosasic(row_start:row_end, col_start:col_end,:);
%                     theData = lst_mosasic(row,col,:); theData = theData(:);
%                     
%                     allR_onTheday =  spatial_corr(allNeigh, theData,allNeigh_onTheday,min_obs);
%                     
%                     if sum(~isnan(allR_onTheday(:))) >= 2
%                         closestNeigh = find_closest_neighbour(allR_onTheday,allNeigh);
%                         
%                         try
%                             mdl = fitlm(closestNeigh,theData);%,'linear','RobustOpts','on'); % predictor, response
%                             lst_filled_step1_daily(row,col) = predict(mdl,closestNeigh(dateIdx, 1));
%                         catch
%                         end
%                         
%                     end
%                 end
%                 
%             end % Loop over row
%         end % Loop over col
%         lst_filled_step1(:,:,dateIdx) = lst_filled_step1_daily;
%         
%         toc
%     end    
% end
% toc
% 
% % STEP_2: Filling by linear resgession with LPRM LST
% tic
% lst_filled_step2 = lst_filled_step1;
% for dateIdx = 1%1:size(date_list_selected,1)
%     tic
%     
%     disp(['R',num2str(Row_stn),'_C',num2str(Col_stn),...
%         '_STEP_02 :',num2str(date_list_selected(dateIdx,1))]);
%             
%     lst_daily = lst_filled_step1(:,:,dateIdx);
%     try % To remove outliers which is out of 95% confidence level
%         [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); 
%         lst_daily = reshape(lst_daily,75,75);
%     catch
%     end
%     
%     lst_filled_step2_daily = single(NaN*ones(size(lst_daily)));
%     for row = noCells+1:noCells*2 % 26 to 50
%         for col = noCells+1:noCells*2 % 26 to 50
%             r = ceil(row/noCells); c = ceil(col/noCells);
%             if isnan(lst_daily(row,col)) == 1 && isnan(LPRM_lst_stn(r,c,dateIdx)) ~= 1
%                 
%                 row_start = row - 1; row_start(row_start<1) = 1;
%                 row_end = row + 1; row_end(row_end>75) = 75;
%                 
%                 col_start = col - 1; col_start(col_start<1) = 1;
%                 col_end = col + 1; col_end(col_end>75) = 75;
%                 
%                 dataNeigh = [];
%                 for i = row_start:row_end
%                     for j = col_start:col_end
%                         lst_grid = lst_filled_step1(i, j, :); lst_grid = lst_grid(:);
%                         
%                         tempMonth = date_list_selected(dateIdx,5);
%                         tempMonth_before = tempMonth - 1; tempMonth_before(tempMonth_before == 0) = 12;
%                         tempMonth_after = tempMonth + 1; tempMonth_after(tempMonth_after == 13) = 1;
%                         
%                         tempIdx = find(tempMonth_before == allMonths |...
%                             tempMonth == allMonths | tempMonth_after == allMonths);
%                         
%                         tempLPRM = LPRM_lst_stn(r,c,tempIdx);
%                         tempLPRM = tempLPRM(:);
%                         
%                         dataNeigh = [dataNeigh;[tempLPRM,lst_grid(tempIdx,1)]];
%                         
%                     end
%                 end
%                 
%                 try                    
%                     mdl = fitlm(dataNeigh(:,1),dataNeigh(:,2),'linear','RobustOpts','on'); % predictor, response                    
%                     lst_filled_step2_daily(row,col) = predict(mdl,LPRM_lst_stn(r,c,dateIdx));
%                 catch
%                 end
%                 
%             end
%         end
%     end
%     
%     % Bias correction of filled values
%     m1 = nanmean(lst_daily(:)); 
%     [~,~,ci1,~] = ttest(lst_daily(:));
%     interval1 = (ci1(2)-ci1(1))/2;
%     
%     m2 = nanmean(lst_filled_step2_daily(:)); 
%     [~,~,ci2,~] = ttest(lst_filled_step2_daily(:));
%     interval2 = (ci2(2)-ci2(1))/2;
%     
%     if  interval1<3 && interval2 <3 % when both 95% intervals are smaller than 3 K
%         Bias = m1 - m2;
%         lst_filled_step2_daily = lst_filled_step2_daily + Bias;        
%         tmp = cat(3,lst_filled_step2_daily,lst_daily);
%         lst_filled_step2_daily = nansum(tmp,3);
%     else
%          lst_filled_step2_daily = lst_daily;
%     end
%     
%     try
%         [lst_filled_step2_daily,~,~] = deleteoutliers(lst_filled_step2_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%         lst_filled_step2_daily = reshape(lst_filled_step2_daily,75,75);
%     catch
%     end
%     
%     %         subplot(2,1,1);
%     %         imagesc(lst_daily)
%     %         colorbar
%     %         axis square
%     %         title('Raw')
%     %
%     %         subplot(2,1,2);
%     %         imagesc(lst_linear_filled_daily)
%     %         colorbar
%     %         axis square
%     %         title('Filled')
%     %
%     %         close all
%     
%     lst_filled_step2(:,:,dateIdx) = lst_filled_step2_daily;
%     
%     toc    
% end
% toc

% STEP_3: Smoothn filled LST
warning('off','all')
tic
disp(['R',num2str(Row_stn),'_C',num2str(Col_stn),...
        '_STEP_3 in progress']);
% lst_filled_step3 = smoothn(lst_filled_step2, 10^-6,'robust');
lst_filled_step3 = smoothn(lst_mosasic, 10^-6,'robust');
lst_filled_step3 = lst_filled_step3(noCells+1:noCells*2,noCells+1:noCells*2,:);
toc


% STEP_4: Saving results
tic
lst_smoothn = lst_filled_step3;
disp(['R',num2str(Row_stn),'_C',num2str(Col_stn),...
        '_STEP_4 in progress']);
save_filename = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist_output = exist(save_filename, 'file');

% if file_exist_output == 2 
%     return
% else
    save(save_filename,'lst_smoothn','-v7.3');    
% end
toc

end

function allR_onTheday =  spatial_corr(allNeigh, theData,allNeigh_onTheday,min_obs)

allNeigh_temp = allNeigh;
theData_temp = reshape(theData,1, 1, []);
theData_temp = repmat(theData_temp,[size(allNeigh_temp,1), size(allNeigh_temp,2),[]]);

nan_test = bsxfun(@minus, theData_temp, allNeigh_temp);
nan_test = isnan(nan_test);
theData_temp(nan_test) = NaN;
allNeigh_temp(nan_test) = NaN;

nodata = bsxfun(@minus, theData_temp, allNeigh_temp);
nodata = ~isnan(nodata);
nodata = nansum(nodata,3);

% Remove means
ez = bsxfun(@minus, theData_temp, nanmean(theData_temp,3));
cz = bsxfun(@minus, allNeigh_temp, nanmean(allNeigh_temp,3));

% Standard Pearson correlation coefficient formula
e2 = ez .^ 2;
c2 = cz .^ 2;
ec = ez .* cz;

allR = nansum(ec, 3) ./ sqrt(nansum(e2, 3) .* nansum(c2, 3));

allR_onTheday = allR;
[tempR, tempC] = find(round(allR_onTheday,4) == 1);
allR_onTheday(nodata < min_obs) = NaN;
allR_onTheday(isnan(allNeigh_onTheday)) = NaN;
allR_onTheday(tempR,tempC) = 1;

end

function closestNeigh = find_closest_neighbour(allR_onTheday,allNeigh)

tempNeigh = allR_onTheday;
[tempR, tempC] = find(round(tempNeigh,4) == 1);
tempNeigh(tempR,tempC) = -9999;
[~,maxIdx] = max(tempNeigh(:));
[r, c] = ind2sub([size(allNeigh,1),size(allNeigh,2)], maxIdx);
closestNeigh = allNeigh(r,c,:); closestNeigh = closestNeigh(:);

end