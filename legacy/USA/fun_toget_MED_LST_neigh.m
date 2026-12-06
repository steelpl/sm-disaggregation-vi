function fun_toget_MED_LST_neigh(i,RES,...
    inputLST, outputFolder,non_completed)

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
no_neigh = noCells;

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

% Reading fine VI at grid where the station is
filePath = [inputLST,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
file_exist_input = exist(filePath, 'file');

filePath = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
file_exist_output = exist(filePath, 'file');

if file_exist_input ~= 2 || file_exist_output == 2
    return
end

lst_mosasic = single(NaN(noCells*3, noCells*3,endInd-startInd+1));
r = 1;
for Row = Row_stn-1:Row_stn+1
    c = 1;
    for Col = Col_stn-1:Col_stn+1
        filePath = [inputLST,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
        file_exist_input = exist(filePath, 'file');
        
        if file_exist_input == 2
            load(filePath); %'lst_combined' at the grid
            
            for dateIdx = 1:size(date_list_selected,1)
                
                lst_daily = lst_combined(:,:,dateIdx);
                if sum(~isnan(lst_daily(:))) > 0
                    [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
                    lst_daily = reshape(lst_daily,noCells,noCells);
                end
                
                lst_mosasic((r-1)*noCells+1:r*noCells,...
                    (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
                
            end
            
        end
        c = c+1;
    end
    r = r+1;
end

% Filling by linear resgession with nearest neighbour
lst_neigh_filled = lst_mosasic(noCells+1:noCells*2,noCells+1:noCells*2,:);
for dateIdx = 1:size(date_list_selected,1)
    tic
    disp(num2str(date_list_selected(dateIdx,1)));
    
    lst_daily = lst_mosasic(:,:,dateIdx);
    try
        lst_daily(noCells+1:noCells*2,noCells+1:noCells*2) = ...
            knnimpute(lst_daily(noCells+1:noCells*2,noCells+1:noCells*2));
    catch
    end
    lst_neigh_filled_daily = lst_daily;
    for row = noCells+1:noCells*2 % 26 to 50
        for col = noCells+1:noCells*2 % 26 to 50
            
            row_start = row - no_neigh; row_end = row + no_neigh;
            col_start = col - no_neigh; col_end = col + no_neigh;
            
            allNeigh_onTheday = lst_mosasic(row_start:row_end, col_start:col_end,dateIdx);
            if isnan(lst_daily(row,col)) == 1 && sum(~isnan(allNeigh_onTheday(:))) > 0
                
                allNeigh = lst_mosasic(row_start:row_end, col_start:col_end,:);
                theData = lst_mosasic(row,col,:); theData = theData(:);
                
                allR_onTheday =  spatial_corr(allNeigh, theData,no_neigh,allNeigh_onTheday,min_obs);                         
                [closestNeigh,RofNeigh] = find_closest_neighbour(allR_onTheday,no_neigh,allNeigh);
                
                if RofNeigh >= 0.90
                    
                    try                                                
                        mdl = fitlm(closestNeigh,theData,'linear','RobustOpts','on'); % predictor, response
%                         % ---------- for test plotting
%                         Intercept  = table2array(mdl.Coefficients(1,1)); % Intercept
%                         Slope = table2array(mdl.Coefficients(2,1)); % Slope
%                         
%                         LST_hat = Intercept+Slope*closestNeigh(dateIdx, 1);
%                         plot(closestNeigh,theData, 'k+');
%                         hold on
%                         plot(closestNeigh(dateIdx, 1), LST_hat, 'bd');
%                         plot([250 310],[250 310], 'r--');
%                         hold off
%                         xlim([250, 310]); ylim([250, 310]);
%                         axis square
%                         xlabel('Neighbour LST');
%                         ylabel('Predicted LST');
%                         
% %                         close all
%                         % ---------------------------------------
%                         lst_neigh_filled_daily(row,col) = closestNeigh(dateIdx, 1);
                        lst_neigh_filled_daily(row,col) = predict(mdl,closestNeigh(dateIdx, 1));
                        
                    catch
                        
                    end
                    
                end
            end
            
        end
    end    
    toc
    
    lst_neigh_filled(:,:,dateIdx) = lst_neigh_filled_daily(noCells+1:noCells*2,noCells+1:noCells*2);
    
end

save_filename = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
save(save_filename,'lst_neigh_filled','-v7.3');

end

function allR_onTheday =  spatial_corr(allNeigh, theData,no_neigh,allNeigh_onTheday,min_obs)

allNeigh_temp = allNeigh;
theData_temp = reshape(theData,1, 1, []);
theData_temp = repmat(theData_temp,[size(allNeigh_temp,1), size(allNeigh_temp,1),[]]);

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
allR_onTheday(nodata < min_obs) = NaN;
allR_onTheday(isnan(allNeigh_onTheday)) = NaN;
allR_onTheday(no_neigh+1,no_neigh+1) = 1;

end

function [closestNeigh, RofNeigh] = find_closest_neighbour(allR_onTheday,no_neigh,allNeigh)

tempNeigh = allR_onTheday;
tempNeigh(no_neigh+1,no_neigh+1) = -9999;
[~,maxIdx] = max(tempNeigh(:));
[r, c] = ind2sub([size(allNeigh,1),size(allNeigh,2)], maxIdx);
closestNeigh = allNeigh(r,c,:); closestNeigh = closestNeigh(:);
RofNeigh = allR_onTheday(r,c);

end

% function fun_toget_MED_LST_neigh(i,RES,...
%     inputLST, outputFolder,non_completed)
% 
% no_neigh = 25; % Starting boundary
% min_obs = 100;
% warning('off','all')
% 
% fileName = non_completed{i, 1};
% 
% formatSpec = '%s %d %s %s';
% Details = textscan(fileName, formatSpec,'Delimiter', '_');
% Row_stn = Details{1, 2};
% Col_stn = char(Details{1,4});
% formatSpec = '%d %s';
% Col_stn = textscan(Col_stn, formatSpec,'Delimiter', '.');
% Col_stn = Col_stn{1, 1};
% 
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
% 
% % To make the list of date from date to date
% date_list = FUN_GenDateList(2010, 2020);
% 
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% % To check input and output
% filePath = [inputLST,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist_input = exist(filePath, 'file');
% 
% filePath = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist_output = exist(filePath, 'file');
% 
% if file_exist_input ~= 2 || file_exist_output == 2
%     return
% end
% 
% lst_mosasic = single(NaN*ones(noCells*3, noCells*3,endInd-startInd+1));
% r = 1;
% for Row = Row_stn-1:Row_stn+1
%     c = 1;
%     for Col = Col_stn-1:Col_stn+1
%         filePath = [inputLST,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
%         file_exist_input = exist(filePath, 'file');
%         
%         if file_exist_input == 2
%             load(filePath); %'lst_combined'
%             
%             for dateIdx = 1:size(date_list_selected,1)
%                 
%                 lst_daily = lst_combined(:,:,dateIdx);
%                 if sum(~isnan(lst_daily(:))) > 0
%                     [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%                     lst_daily = reshape(lst_daily,noCells,noCells);
%                 end
%                 
%                 lst_mosasic((r-1)*noCells+1:r*noCells,...
%                     (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
%                 
%             end
%             
%         end
%         c = c+1;
%     end
%     r = r+1;
% end
% 
% % Filling by linear resgession with nearest neighbour
% Knowledge = [];
% lst_neigh_filled = lst_mosasic(noCells+1:noCells*2,noCells+1:noCells*2,:);
% for dateIdx = 1:size(date_list_selected,1)
%     tic
%     disp(num2str(date_list_selected(dateIdx,1)));
%     
%     lst_daily = lst_mosasic(:,:,dateIdx);
%     lst_neigh_filled_daily = lst_daily;
%     for row = noCells+1:noCells*2 % 26 to 50
%         for col = noCells+1:noCells*2 % 26 to 50
%             
%             allNeigh_onTheday = lst_mosasic(row-noCells:row+noCells,...
%                 col-noCells:col+noCells,dateIdx);
%             if isnan(lst_daily(row,col)) == 1 && sum(~isnan(allNeigh_onTheday(:))) > 0
%                 allR_onTheday = NaN; % Initialization
%                 
%                 row_start = row - no_neigh; row_end = row + no_neigh;                
%                 col_start = col - no_neigh; col_end = col + no_neigh;
%                 
%                 allNeigh_onTheday = lst_mosasic(row_start:row_end, col_start:col_end,dateIdx);                
%                 
%                 allNeigh = lst_mosasic(row_start:row_end, col_start:col_end,:);
%                 theData = lst_mosasic(row,col,:); theData = theData(:);
%                 
%                 allNeigh_temp = allNeigh;
%                 theData_temp = reshape(theData,1, 1, []);
%                 theData_temp = repmat(theData_temp,[size(allNeigh_temp,1), size(allNeigh_temp,1),[]]);
%                 
%                 nan_test = bsxfun(@minus, theData_temp, allNeigh_temp);
%                 nan_test = isnan(nan_test);
%                 theData_temp(nan_test) = NaN;
%                 allNeigh_temp(nan_test) = NaN;
%                 
%                 nodata = bsxfun(@minus, theData_temp, allNeigh_temp);
%                 nodata = ~isnan(nodata);
%                 nodata = nansum(nodata,3);
%                 
%                 % Remove means
%                 ez = bsxfun(@minus, theData_temp, nanmean(theData_temp,3));
%                 cz = bsxfun(@minus, allNeigh_temp, nanmean(allNeigh_temp,3));
%                 
%                 % Standard Pearson correlation coefficient formula
%                 e2 = ez .^ 2;
%                 c2 = cz .^ 2;
%                 ec = ez .* cz;
%                 
%                 allR = nansum(ec, 3) ./ sqrt(nansum(e2, 3) .* nansum(c2, 3));
%                 
%                 allR_onTheday = allR;
%                 allR_onTheday(nodata < min_obs) = NaN;
%                 allR_onTheday(isnan(allNeigh_onTheday)) = NaN;
%                 allR_onTheday(26,26) = 1;                
%                 
%                 if sum(~isnan(allR_onTheday(:))) > 1
%                     
%                     tempNeigh = allR_onTheday;
%                     tempNeigh(26,26) = -9999;
%                     [~,maxIdx] = max(tempNeigh(:));
%                     [r, c] = ind2sub([size(allNeigh,1),size(allNeigh,2)], maxIdx);
%                     closestNeigh = allNeigh(r,c,:); closestNeigh = closestNeigh(:);
%                                         
%                     tempIDX = 0;
%                     if isempty(Knowledge) ~= 1
%                         
%                         X = [row, col, row+r-26, col+c-26];
%                         [~,tempIDX]=ismember(X,Knowledge(:,1:4),'rows');
%                         
%                     end
%                     
%                     if tempIDX > 0 % using past knowledge
%                         Intercept = Knowledge(tempIDX, 5);
%                         Slope = Knowledge(tempIDX, 6);
%                         
%                         closestNeigh_onTheday = closestNeigh(dateIdx, 1);
%                         lst_neigh_filled_daily(row,col) = Intercept + Slope*closestNeigh_onTheday;
%                         
%                     else                        
%                         try
%                             mdl = fitlm(closestNeigh,theData,'linear','RobustOpts','on'); % predictor, response
%                             Intercept  = table2array(mdl.Coefficients(1,1)); % Intercept
%                             Slope = table2array(mdl.Coefficients(2,1)); % Slope
%                             
%                             closestNeigh_onTheday = closestNeigh(dateIdx, 1);
%                             lst_neigh_filled_daily(row,col) = Intercept + Slope*closestNeigh_onTheday;
%                                                         
%                             if isempty(Knowledge) == 1 % first trial
%                                 Knowledge = [Knowledge; row, col, row+r-26, col+c-26, Intercept, Slope];
%                                 
%                             elseif isempty(Knowledge) ~= 1 % recording when no record                                          
%                                 X = [row, col, row+r-26, col+c-26];
%                                 [~,tempIDX]=ismember(X,Knowledge(:,1:4),'rows');                                                                
%                                 
%                                 if tempIDX == 0
%                                     Knowledge = [Knowledge; row, col, row+r-26, col+c-26, Intercept, Slope];
%                                 end                                
%                             end                            
%                             
%                         catch
%                             
%                         end
%                     end
%                     
%                 end
%             end
%         end
%     end    
%     
%     lst_neigh_filled(:,:,dateIdx) = lst_neigh_filled_daily(noCells+1:noCells*2,noCells+1:noCells*2);
%     
%     toc
% end
% 
% save_filename = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% save(save_filename,'lst_neigh_filled','-v7.3');
% 
% end

% function fun_toget_MED_LST_neigh(i,RES,...
%     inputLST, outputFolder,non_completed)
% 
% fileName = non_completed{i, 1};
% 
% formatSpec = '%s %d %s %s';
% Details = textscan(fileName, formatSpec,'Delimiter', '_');
% Row_stn = Details{1, 2};
% Col_stn = char(Details{1,4});
% formatSpec = '%d %s';
% Col_stn = textscan(Col_stn, formatSpec,'Delimiter', '.');
% Col_stn = Col_stn{1, 1};
% 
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
% 
% % To make the list of date from date to date
% date_list = FUN_GenDateList(2010, 2020);
% 
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
% endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing
% 
% 
% % (1) Reading fine VI at grid where the station is
% filePath = [inputLST,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist_input = exist(filePath, 'file');
% 
% filePath = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist_output = exist(filePath, 'file');
% 
% if file_exist_input ~= 2 || file_exist_output == 2
%     return
% end
% 
% filePath = [inputLST,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% load(filePath); %'lst_combined' at the grid
% 
% lst_mosasic = single(NaN*ones(noCells*3, noCells*3,endInd-startInd+1));
% r = 1;
% for Row = Row_stn-1:Row_stn+1
%     c = 1;
%     for Col = Col_stn-1:Col_stn+1
%         filePath = [inputLST,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
%         file_exist_input = exist(filePath, 'file');
% 
%         if file_exist_input == 2
%             load(filePath); %'lst' at the grid
% 
%             for dateIdx = 1:size(date_list_selected,1)
% 
%                 lst_daily = lst_combined(:,:,dateIdx);
%                 if sum(~isnan(lst_daily(:))) > 0
%                     [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%                     lst_daily = reshape(lst_daily,noCells,noCells);
%                 end
% 
%                 lst_mosasic((r-1)*noCells+1:r*noCells,...
%                     (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
% 
%             end
% 
%         end
%         c = c+1;
%     end
%     r = r+1;
% end
% 
% % Filling by linear resgession with nearest neighbour
% lst_neigh_filled = lst_mosasic(noCells+1:noCells*2,noCells+1:noCells*2,:);
% for dateIdx = 1:size(date_list_selected,1)
%     tic
%     disp(num2str(date_list_selected(dateIdx,1)));
%     
%     lst_daily = lst_mosasic(:,:,dateIdx);
%     
%     if sum(~isnan(lst_daily(:))) > 0
%         [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%         lst_daily = reshape(lst_daily,noCells*3,noCells*3);
%     end
%     
%     lst_neigh_filled_daily = lst_daily;
%     for row = noCells+1:noCells*2 % 26 to 50
%         for col = noCells+1:noCells*2 % 26 to 50
%             
%             allNeigh_onTheday_max = lst_mosasic(row-noCells:row+noCells,...
%                 col-noCells:col+noCells,dateIdx);
%             
%             if isnan(lst_daily(row,col)) == 1 && sum(~isnan(allNeigh_onTheday_max(:))) > 0
%                 no_neigh = 5; % Starting boundary
%                 allR_onTheday = NaN;
%                 while sum(~isnan(allR_onTheday(:))) <= 1
%                     
%                     no_neigh = no_neigh + 1;                    
%                     
%                     if no_neigh > noCells
%                         break
%                     end
%                     
%                     row_start = row - no_neigh; row_end = row + no_neigh;                    
%                     col_start = col - no_neigh; col_end = col + no_neigh;                     
%                     
%                     allNeigh_onTheday = lst_mosasic(row_start:row_end, col_start:col_end,dateIdx);
%                     if sum(~isnan(allNeigh_onTheday(:))) > 0
%                         
%                         allNeigh = lst_mosasic(row_start:row_end, col_start:col_end,:);
%                         theData = lst_mosasic(row,col,:); theData = theData(:);
%                         
%                         allR = single(NaN*ones(size(allNeigh,1),size(allNeigh,2)));
%                         allP = single(NaN*ones(size(allNeigh,1),size(allNeigh,2)));
%                         for i = 1:size(allNeigh,1)
%                             for j = 1:size(allNeigh,2)
%                                 tempData = allNeigh(i,j,:); tempData = tempData(:);
%                                 if isnan(allNeigh_onTheday(i,j)) ~= 1 ||...
%                                         isequaln(theData,tempData) == 1                                    
%                                     
%                                     [tempR,tempP] = corrcoef(theData,tempData,'rows','pairwise');
%                                     tempR = tempR(2,1); tempP = tempP(2,1);
%                                     if isnan(tempR) ~=1
%                                         allR(i,j) = tempR;
%                                         allP(i,j) = tempP;
%                                         if isequaln(theData,tempData) == 1
%                                             theRowCol = [i,j];
%                                         end
%                                     end
%                                 end
%                             end
%                         end
%                         
%                         allR_onTheday = allR;
%                         allR_onTheday(allP > 0.05) = NaN;
%                         allR_onTheday(isnan(allNeigh_onTheday)) = NaN;
%                         allR_onTheday(theRowCol(1,1),theRowCol(1,2)) = 1;
%                     end
%                     
%                 end
%                 
%                 if sum(~isnan(allR_onTheday(:))) > 1
%                     try
%                         tempNeigh = [allR_onTheday(:)];
%                         
%                         tempLidx = sub2ind([size(allNeigh,1),size(allNeigh,2)],...
%                             theRowCol(1,1),theRowCol(1,2));
%                         
%                         Edist = pdist2(tempNeigh(tempLidx,:),tempNeigh,'euclidean');
%                         Edist(1,tempLidx) = 9999;
%                         [~,minIdx] = min(Edist);
%                         [r, c] = ind2sub([size(allNeigh,1),size(allNeigh,2)], minIdx);
%                         
%                         closestNeigh = allNeigh(r,c,:); closestNeigh = closestNeigh(:);
%                         
%                         warning('off','all')
%                         mdl = fitlm(closestNeigh,theData,'linear','RobustOpts','on'); % predictor, response
%                         Intercept  = table2array(mdl.Coefficients(1,1)); % Intercept
%                         Slope = table2array(mdl.Coefficients(2,1)); % Slope                  
%                         
% %                         LST_hat = Intercept+Slope*closestNeigh;
% %                         plot(theData, closestNeigh, 'k+');
% %                         hold on
% %                         plot(closestNeigh, LST_hat, 'b-');
% %                         hold off
% %                         
% %                         close all
%                         
%                         closestNeigh_onTheday = closestNeigh(dateIdx, 1);
%                         lst_neigh_filled_daily(row,col) = Intercept + Slope*closestNeigh_onTheday;
%                     catch
%                     end
%                     
%                 end
%             end
%         end
%     end
%     
% %     subplot(2,1,1)
% %     imagesc(lst_daily(noCells+1:noCells*2,noCells+1:noCells*2))
% %     axis square
% %     colorbar
% %     
% %     subplot(2,1,2)
% %     imagesc(lst_neigh_filled_daily(noCells+1:noCells*2,noCells+1:noCells*2))
% %     axis square
% %     colorbar
% %     
% %     close all
%     
%     lst_neigh_filled(:,:,dateIdx) = lst_neigh_filled_daily(noCells+1:noCells*2,noCells+1:noCells*2);
%     
%     toc
%     
% end
% 
% 
% save_filename = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% save(save_filename,'lst_neigh_filled','-v7.3');
% 
% end

% function fun_toget_MED_LST_neigh(precipitation,...
%     RES,indices,all_stn_inform,outputFolder)
% 
% cellSizeCoarse = 0.25; % in degree
% window_size = 10; % to be flexible (?)
% 
% if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
%     cellSizeFine = 0.002604344781574; % in degree
% elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
%     cellSizeFine = 0.01; % in degree
% end
% 
% cellSizeRatio =cellSizeCoarse/cellSizeFine;
% noCells = round(cellSizeRatio);
% 
% % To make the list of date from date to date
% date_list = FUN_GenDateList(2010, 2020);
% 
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
% endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing
% 
% stnidx = indices(1,1);
% 
% Row_stn = all_stn_inform{stnidx,6};
% Col_stn = all_stn_inform{stnidx,7};
% 
% % p_stn = precipitation(ROW_stn, COL_stn,:); p_stn = p_stn(:);
% % lst25km_stn = LST_25km(ROW_stn, COL_stn,:); lst25km_stn = lst25km_stn(:);
% % [lst25km_stn,~,~] = deleteoutliers(lst25km_stn,0.05,1); % To remove outliers which is out of 95% confidence level
% 
% % (1) Reading fine VI at grid where the station is
% inputLST = 'LST_MED_combined_daily';
% filePath = [inputLST,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist_input = exist(filePath, 'file');
% 
% filePath = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% file_exist_output = exist(filePath, 'file');
% 
% if file_exist_input ~= 2 || file_exist_output == 2
%     return
% end
% 
% % Land Surface Temperature
% lst_mosasic = single(NaN*ones(noCells*3, noCells*3,endInd-startInd+1));
% r = 1;
% for Row = Row_stn-1:Row_stn+1
%     c = 1;
%     for Col = Col_stn-1:Col_stn+1
%         filePath = [inputLST,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
%         file_exist_input = exist(filePath, 'file');
%         
%         if file_exist_input == 2
%             load(filePath); %'lst' at the grid
%             
%             for dateIdx = 1:size(date_list_selected,1)
%                 
%                 lst_daily = lst_combined(:,:,dateIdx);
%                 if sum(~isnan(lst_daily(:))) > 0
%                     [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%                     lst_daily = reshape(lst_daily,noCells,noCells);
%                 end
%                 
%                 lst_mosasic((r-1)*noCells+1:r*noCells,...
%                     (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
%                 
%             end
%             
%         end
%         c = c+1;
%     end
%     r = r+1;
% end
% 
% % Precipitation
% p_mosasic = single(NaN*ones(noCells*3, noCells*3,endInd-startInd+1));
% for dateIdx = 1:size(date_list_selected,1)
%     daily_p_mosasic = single(NaN*ones(3, 3));
%     r = 1;
%     for Row = Row_stn-1:Row_stn+1
%         c = 1;
%         for Col = Col_stn-1:Col_stn+1
%             
%             tempP = precipitation(Row, Col, dateIdx);
%             tempP(isnan(tempP)) = 0;
%             daily_p_mosasic(r,c) = tempP;
%         end
%         p_mosasic(:,:,dateIdx) = imresize(daily_p_mosasic,cellSizeRatio, 'nearest');
%     end
% end
% 
% % For making list of neighbours
% Neigh = single(NaN*ones(noCells^2,(endInd_pro-startInd_pro+1)*9,3));
% for Lidx = 1:noCells^2
%     tic
%     [row_grid, col_grid] = ind2sub([noCells,noCells],Lidx);
%     row_grid = row_grid + noCells;
%     col_grid = col_grid + noCells;
%     
%     tempNeigh = [];
%     for row = row_grid-1:row_grid+1
%         for col = col_grid-1:col_grid+1
%             
%             %             Row = ceil(row/noCells); Col = ceil(row/noCells);
%             for dateIdx = startInd_pro:endInd_pro
%                 
%                 allLST = lst_mosasic(row-floor(noCells/2):row+floor(noCells/2),...
%                     col-floor(noCells/2):col+floor(noCells/2),dateIdx);
%                 allLST = allLST(:);
%                 
%                 tempLST = lst_mosasic(row,col,dateIdx-window_size:dateIdx-1);
%                 tempLST = tempLST(:);
%                 
%                 theLST = lst_mosasic(row,col,dateIdx)/nanmean(allLST);
%                 tempPreci = p_mosasic(row,col,dateIdx-1); tempPreci(isnan(tempPreci)) = 0;
%                 
%                 tempNeigh = [tempNeigh; nanmean(tempLST),tempPreci,theLST];
%                 
%             end
%         end
%     end
%     
%     Neigh(Lidx,:,:) = tempNeigh;
%     toc
% end
% 
% % Filling using nearest neighbours
% temp_lst_mosasic = lst_mosasic;
% for row = noCells+1:noCells*2
%     tic
%     for col = noCells+1:noCells*2
%         Lidx = sub2ind([noCells, noCells], row-noCells, col-noCells);
%         conditions = Neigh(Lidx,:,:); conditions = reshape(conditions,[(endInd_pro-startInd_pro+1)*9,3]);
%         
%         [any_nan_rows, ~] = find(isnan(conditions));
%         conditions(any_nan_rows,:) = [];
%         
%         meanLSTs = conditions(:,1);
%         Ps = conditions(:,2);
%         LSTs = conditions(:,3);
%         
%         for dateIdx = 1:size(date_list_selected,1)
%             
%             if isnan(lst_mosasic(row,col,dateIdx)) == 1
%                 
%                 startPeriod = dateIdx-window_size; startPeriod(startPeriod<1) = 1;
%                 endPeriod = dateIdx-1; endPeriod(endPeriod<1) = 1;
%                 
%                 tempLST = lst_mosasic(row,col,startPeriod:endPeriod); tempLST = tempLST(:);
%                 tempPreci = precipitation(row, col,endPeriod); tempPreci = tempPreci(:);
%                 tempPreci(isnan(tempPreci)) = 0;
%                 
%                 if isnan(nanmean(tempLST)) ~= 1
%                     
%                     maxLst = max([meanLSTs;nanmean(tempLST)]);
%                     maxPreci = max([Ps;tempPreci]);
%                     
%                     meanLSTs = meanLSTs/maxLst;
%                     Ps = Ps/maxPreci;
%                     
%                     theCondition = [nanmean(tempLST)/maxLst,tempPreci/maxPreci];
%                     
%                     Edist = pdist2(theCondition,[meanLSTs,Ps],'euclidean');
%                     [minDist,minIdx] = min(Edist);
%                     
%                     allLST = lst_mosasic(row-floor(noCells/2):row+floor(noCells/2),...
%                         col-floor(noCells/2):col+floor(noCells/2),dateIdx);
%                     allLST = allLST(:);
%                     if isnan(nanmean(allLST)) ~= 1 && minDist < 0.1*sqrt(2)
%                         temp_lst_mosasic(row,col,dateIdx) = LSTs(minIdx,1)*nanmean(allLST);
%                     end
%                     
%                 end
%             end
%         end
%     end
%     toc
% end
% lst_mosasic = temp_lst_mosasic;
% 
% 
% % Filling by linear resgession
% temp_lst_mosasic = lst_mosasic;
% for row = noCells+1:noCells*2
%     tic
%     for col = noCells+1:noCells*2
%         allNeigh = lst_mosasic(row-noCells:row+noCells,...
%             col-noCells:col+noCells,:);
%         theData = lst_mosasic(row,col,:); theData = theData(:);
%         
%         allR = single(NaN*ones(51,51));
%         allP = single(NaN*ones(51,51));
%         %         allBias = single(NaN*ones(25,25));
%         for i = 1:size(allNeigh,1)
%             for j = 1:size(allNeigh,2)
%                 tempData = allNeigh(i,j,:); tempData = tempData(:);
%                 [tempR,tempP] = corrcoef(theData,tempData,'rows','pairwise');
%                 tempR = tempR(2,1); tempP = tempP(2,1);
%                 if isnan(tempR) ~=1
%                     allR(i,j) = tempR;
%                     allP(i,j) = tempP;
%                     if round(tempR,4) == 1
%                         %                         theRowCol = [i,j];
%                     end
%                 end
%                 
%                 %                 tempBias = nanmean(theData) - nanmean(tempData);
%                 %                 if isnan(tempBias) ~=1
%                 %                     allBias(i,j) = tempBias;
%                 %                 end
%                 
%             end
%         end
%         
%         for dateIdx = 1:size(date_list_selected,1)
%             allR_onTheday = allR;
%             %             allBias_onTheday = allBias;
%             if isnan(lst_mosasic(row,col,dateIdx)) == 1
%                 allNeigh_onTheday = lst_mosasic(row-noCells:row+noCells,col-noCells:col+noCells,dateIdx);
%                 
%                 allR_onTheday(allP > 0.05) = NaN;
%                 %                 allBias_onTheday(allP > 0.05) = NaN;
%                 
%                 allR_onTheday(isnan(allNeigh_onTheday)) = NaN;
%                 %                 allBias_onTheday(isnan(allNeigh_onTheday)) = NaN;
%                 
%                 allR_onTheday(26,26) = 1;
%                 %allBias_onTheday(26,26) = 0;
%                 if sum(~isnan(allR_onTheday(:))) > 1 && allP(26,26) <= 0.05
%                     tempNeigh = [allR_onTheday(:)];%, allBias_onTheday(:)/max(abs(allBias_onTheday(:)))];
%                     
%                     tempLidx = sub2ind([size(allNeigh,1),size(allNeigh,2)],...
%                         26,26);
%                     
%                     Edist = pdist2(tempNeigh(tempLidx,:),tempNeigh,'euclidean');
%                     Edist(1,tempLidx) = 9999;
%                     [~,minIdx] = min(Edist);
%                     [r, c] = ind2sub([size(allNeigh,1),size(allNeigh,2)], minIdx);
%                     
%                     closestNeigh = allNeigh(r,c,:); closestNeigh = closestNeigh(:);
%                     
%                     warning('off','all')
%                     mdl = fitlm(closestNeigh,theData);
%                     Intercept  = table2array(mdl.Coefficients(1,1)); % Intercept
%                     Slope = table2array(mdl.Coefficients(2,1)); % Slope
%                     
%                     %                     LST_hat = Intercept+Slope*closestNeigh;
%                     %                     plot(theData, closestNeigh, 'k+');
%                     %                     hold on
%                     %                     plot(closestNeigh, LST_hat, 'b-');
%                     %                     hold off
%                     
%                     closestNeigh_onTheday = closestNeigh(dateIdx, 1);
%                     temp_lst_mosasic(row,col,dateIdx) = Intercept + Slope*closestNeigh_onTheday;
%                 end
%                 
%             end
%         end
%     end
%     toc
% end
% lst_mosasic = temp_lst_mosasic;
% 
% lst_filled = lst_mosasic(noCells+1:noCells*2,noCells+1:noCells*2,:);
% 
% % filePath = [inputLST,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% % load(filePath); %'lst_combined' at the grid
% 
% save_filename = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% save(save_filename,'lst_filled','-v7.3');
% 
% end


% k = 1;
% lst = single(NaN*ones(noCells,noCells,endInd-startInd+1));
% for i = startInd:endInd
%     tic
%     disp(['ROW_',num2str(ROW_stn),'_','COL_',num2str(COL_stn),' - ',num2str(date_list(i,1))]); % yyyymmdd
%     
%     tempLSTs = single(NaN*ones(noCells*3,noCells*3,3));
%     kk = 1;
%     for ii = i-1:i+1
%         if date_list(ii,2) >= 100
%             yyyyDoy = [num2str(date_list(ii,3)),num2str(date_list(ii,2))];
%         elseif date_list(ii,2) < 100
%             yyyyDoy = [num2str(date_list(ii,3)),'0',num2str(date_list(ii,2))];
%         end
%         
%         files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
%         tempLST = NaN*ones(noCells*3,noCells*3);
%         if isempty(files) ~=1
%             
%             files = dir([inputLST,'/*',yyyyDoy,'*','QC','*.tif']);
%             tempQC = GRIDobj([inputLST,'/',files(1).name]); tempQC = tempQC.Z;
%             tempQC = tempQC(startRow-noCells:startRow+noCells-1+noCells,...
%                 startCol-noCells:startCol+noCells-1+noCells);
%             
%             tempQC = dec2bin(tempQC,8);
%             
%             tempQC12 = tempQC(:,1:2); tempQC12 = bin2dec(tempQC12);
%             %     tempQC12 = reshape(tempQC12, 2526, 5825);
%             tempQC34 = tempQC(:,3:4); tempQC34 = bin2dec(tempQC34);
%             %     tempQC34 = reshape(tempQC34, 2525, 5825);
%             
%             qualChk = int8(zeros(size(tempQC,1),1));
%             qualChk(tempQC12 == 0 & tempQC34 == 0) = 1; % good quality
%             qualChk = reshape(qualChk, noCells*3, noCells*3);
%             
%             files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
%             tempLST = GRIDobj([inputLST,'/',files(1).name]); tempLST = tempLST.Z;
%             tempLST = tempLST(startRow-noCells:startRow+noCells-1+noCells,...
%                 startCol-noCells:startCol+noCells-1+noCells);
%             
%             tempLST(tempLST==0 | tempLST<7500 | tempLST>65535 | qualChk==0) = NaN;
%             tempLST = tempLST*0.02;
%         end
%         
%         tempLSTs(:,:,kk) = tempLST;
%         
%         kk = kk+1;        
%     end
%     
%     warning('off','all')
%     tempLST = smoothn(tempLSTs,'robust'); 
%     tempLST = tempLST(noCells+1:noCells*2,noCells+1:noCells*2,2);    
%     
%     lst(:,:,k) = single(tempLST);
%     
%     k = k+1;
%     
%     toc
% end
% 
% % [lst,~,~] = deleteoutliers(lst(:),0.05,1); % To remove outliers which is out of 95% confidence level
% % lst = reshape(lst,noCells,noCells,[]);
% 
% save_filename = [outputFolder,'/',...
%     'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
% save(save_filename,'lst','-v7.3');
% 
% end


% function fun_toget_MED_LST(RES,indices,all_stn_inform,outputFolder)
% 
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
% 
% stnidx = indices(1,1);
% 
% ROW_stn = all_stn_inform{stnidx,6};
% rowStart_region= all_stn_inform{stnidx,10};
% 
% COL_stn = all_stn_inform{stnidx,7};
% colStart_region= all_stn_inform{stnidx,11};
% 
% % (1) Reading fine VI at grid where the station is
% startRow = rowStart_region; startCol = colStart_region;
% inputLST = ['MODIS_LST_',RES];
% 
% % To make the list of date from date to date
% date_list = FUN_GenDateList(2010, 2020);
% 
% % Start date of timeseries
% startDate = 20120801; % Input Start Date
% startInd = find(startDate == date_list(:,1));
% 
% % End date of timeseries
% endDate = 20151231; % Input End Date
% endInd = find(endDate == date_list(:,1));
% 
% k = 1;
% lst = single(NaN*ones(noCells,noCells,endInd-startInd+1));
% for i = startInd:endInd
%     tic
%     disp(['ROW_',num2str(ROW_stn),'_','COL_',num2str(COL_stn),' - ',num2str(date_list(i,1))]); % yyyymmdd
%     if date_list(i,2) >= 100
%         yyyyDoy = [num2str(date_list(i,3)),num2str(date_list(i,2))];
%     elseif date_list(i,2) < 100
%         yyyyDoy = [num2str(date_list(i,3)),'0',num2str(date_list(i,2))];
%     end
%     
%     files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);        
%     tempLST = NaN*ones(noCells,noCells);
%     if isempty(files) ~=1        
%         
%         files = dir([inputLST,'/*',yyyyDoy,'*','QC','*.tif']);
%         tempQC = GRIDobj([inputLST,'/',files(1).name]); tempQC = tempQC.Z;        
%         tempQC = tempQC(startRow:startRow+noCells-1,startCol:startCol+noCells-1);
%         
%         tempQC = dec2bin(tempQC,8);
%         
%         tempQC12 = tempQC(:,1:2); tempQC12 = bin2dec(tempQC12);
%         %     tempQC12 = reshape(tempQC12, 2526, 5825);
%         tempQC34 = tempQC(:,3:4); tempQC34 = bin2dec(tempQC34);
%         %     tempQC34 = reshape(tempQC34, 2525, 5825);
%         
%         qualChk = int8(zeros(size(tempQC,1),1));
%         qualChk(tempQC12 == 0 & tempQC34 == 0) = 1; % good quality
%         qualChk = reshape(qualChk, noCells, noCells);
%         
%         files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
%         tempLST = GRIDobj([inputLST,'/',files(1).name]); tempLST = tempLST.Z;        
%         tempLST = tempLST(startRow:startRow+noCells-1,startCol:startCol+noCells-1);
%         
%         tempLST(tempLST==0 | tempLST<7500 | tempLST>65535 | qualChk==0) = NaN;
%         tempLST = tempLST*0.02;
%         
%     end
%     
%     lst(:,:,k) = single(tempLST);    
%     
%     k = k+1;
%     
%     toc    
% end
% 
% [lst,~,~] = deleteoutliers(lst(:),0.05,1); % To remove outliers which is out of 95% confidence level
% lst = reshape(lst,noCells,noCells,[]);
% 
% save_filename = [outputFolder,'/',...
%     'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
% save(save_filename,'lst','-v7.3');
% 
% end