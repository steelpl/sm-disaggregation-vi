function fun_combine_MED_LST(i, RES,outputFolder,non_completed)

fileName = non_completed{i, 1};

formatSpec = '%s %d %s %s';
Details = textscan(fileName, formatSpec,'Delimiter', '_');
ROW_stn = Details{1, 2};
COL_stn = char(Details{1,4});
formatSpec = '%d %s';
COL_stn = textscan(COL_stn, formatSpec,'Delimiter', '.');
COL_stn = COL_stn{1, 1};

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

% Reading LST at grid where the station is
inputTERRA = 'LST_MED_MOD11A1';
filePath = [inputTERRA,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
file_exist_input_TERRA = exist(filePath, 'file');

inputAQUA = 'LST_MED_MYD11A1';
filePath = [inputAQUA,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
file_exist_input_AQUA = exist(filePath, 'file');

filePath = [outputFolder,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
file_exist_output = exist(filePath, 'file');

if file_exist_input_TERRA ~= 2 || file_exist_input_AQUA ~= 2 || file_exist_output == 2
    return
end

inputTERRA = 'LST_MED_MOD11A1';
filePath = [inputTERRA,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
file_exist_input_TERRA = exist(filePath, 'file');

if file_exist_input_TERRA ~= 2 % Nothing to use
    
    lst_combined = single(NaN(noCells, noCells,endInd-startInd+1));
    
elseif file_exist_input_TERRA == 2
    
    % Mosaic TERRA LST - 10:30 PM
    lst_terra_mosasic = single(NaN(noCells*3, noCells*3,endInd-startInd+1));
    r = 1;
    for Row = ROW_stn-1:ROW_stn+1
        c = 1;
        for Col = COL_stn-1:COL_stn+1
            filePath = [inputTERRA,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
            file_exist_input_TERRA = exist(filePath, 'file');
            
            if file_exist_input_TERRA == 2
                load(filePath); %'lst' at the grid
                
                for dateIdx = 1:size(date_list_selected,1)
                    
                    lst_daily = lst(:,:,dateIdx);
                    if sum(~isnan(lst_daily(:))) > 0
                        [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
                        lst_daily = reshape(lst_daily,noCells,noCells);
                    end
                    
                    lst_terra_mosasic((r-1)*noCells+1:r*noCells,...
                        (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
                    
                end
                
            end
            c = c+1;
        end
        r = r+1;
    end
    
    % Mosaic AQUA LST - 01:30 AM
    lst_aqua_mosasic = single(NaN(noCells*3, noCells*3,endInd-startInd+1));
    r = 1;
    for Row = ROW_stn-1:ROW_stn+1
        c = 1;
        for Col = COL_stn-1:COL_stn+1
            filePath = [inputAQUA,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
            file_exist_input_AQUA = exist(filePath, 'file');
            
            if file_exist_input_AQUA == 2
                load(filePath); %'lst' at the grid
                
                for dateIdx = 1:size(date_list_selected,1)
                    
                    lst_daily = lst(:,:,dateIdx);
                    if sum(~isnan(lst_daily(:))) > 0
                        [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
                        lst_daily = reshape(lst_daily,noCells,noCells);
                    end
                    
                    lst_aqua_mosasic((r-1)*noCells+1:r*noCells,...
                        (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
                    
                end
                
            end
            c = c+1;
        end
        r = r+1;
    end
    
    % Filling Aqua by Terra - Usually Terra > Aqua at nighttime
    for row = noCells+1:noCells*2 % 26 to 50
        tic
        
        for col = noCells+1:noCells*2 % 26 to 50
            for dateIdx = 1:size(date_list_selected,1)
                if isnan(lst_aqua_mosasic(row,col,dateIdx)) == 1 &&...
                        isnan(lst_terra_mosasic(row,col,dateIdx)) ~= 1
                    
                    meanAqua = NaN;meanTerra = NaN;
                    interval_Aqua = 9999; interval_Terra = 9999;
                    count = 0; err_count = 0;
                    no_neigh = 3; % Starting boundary 7 x 7 = 49 grid cells
                    while count == err_count
                        
                        if no_neigh > noCells
                            break
                        end
                        
                        try
                            neighAqua = lst_aqua_mosasic(row-no_neigh:row+no_neigh,...
                                col-no_neigh:col+no_neigh,dateIdx);
                            meanAqua = nanmean(neighAqua(:));
                            [~,~,ci_Aqua,~] = ttest(neighAqua(:));
                            interval_Aqua = (ci_Aqua(2)-ci_Aqua(1))/2;
                            
                            neighTerra = lst_terra_mosasic(row-no_neigh:row+no_neigh,...
                                col-no_neigh:col+no_neigh,dateIdx);
                            meanTerra = nanmean(neighTerra(:));
                            [~,~,ci_Terra,~] = ttest(neighTerra(:));
                            interval_Terra = (ci_Terra(2)-ci_Terra(1))/2;
                            
                            if isnan(meanAqua) == 1 || isnan(meanTerra) == 1 ||...
                                    isnan(interval_Aqua) == 1 || isnan(interval_Terra) == 1 ||...
                                    interval_Aqua > 1 || interval_Terra > 1
                                
                                err_count = err_count + 1;
                                no_neigh = no_neigh + 1; % Increasing size of neighbour
                            end
                            
                        catch MyErr
                            err_count = err_count + 1;
                            no_neigh = no_neigh + 1; % Increasing size of neighbour
                        end
                        count = count + 1;
                        
                    end
                    
                    if isnan(meanAqua) ~= 1 && isnan(meanTerra) ~= 1 &&...
                            isnan(interval_Aqua) ~= 1 && isnan(interval_Terra) ~= 1 &&...
                            interval_Aqua <= 1 && interval_Terra <= 1
                        
                        deltaLocalTemp = meanTerra - meanAqua;
                        
                        lst_aqua_mosasic(row,col,dateIdx) =...
                            lst_terra_mosasic(row,col,dateIdx) - deltaLocalTemp;
                        
                    end
                    
                end
            end
        end
        toc
    end
    
    lst_combined = lst_aqua_mosasic(noCells+1:noCells*2,noCells+1:noCells*2,:);
    
end

save_filename = [outputFolder,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
save(save_filename,'lst_combined','-v7.3');

end

% function fun_combine_MED_LST(i, RES,outputFolder,non_completed)
% 
% fileName = non_completed{i, 1};
% 
% formatSpec = '%s %d %s %s';
% Details = textscan(fileName, formatSpec,'Delimiter', '_');
% ROW_stn = Details{1, 2};
% COL_stn = char(Details{1,4});
% formatSpec = '%d %s';
% COL_stn = textscan(COL_stn, formatSpec,'Delimiter', '.');
% COL_stn = COL_stn{1, 1};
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
% Row_start = ROW_stn - 1; Row_start(Row_start<1) = 1;
% Row_end = ROW_stn + 1; Row_end(Row_end>101) = 101;
% 
% Col_start = COL_stn - 1; Col_start(Col_start<1) = 1;
% Col_end = COL_stn + 1; Col_end(Col_end>233) = 233;
% 
% RowCol = []; % Indices of neighbours
% for row = Row_start:Row_end
%     for col = Col_start:Col_end
%         RowCol = [RowCol;row,col];
%     end
% end
% 
% % Reading LST at grid where the station is
% inputTERRA = 'LST_MED_MOD11A1';
% filePath = [inputTERRA,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
% file_exist_input_TERRA = exist(filePath, 'file');
% 
% inputAQUA = 'LST_MED_MYD11A1';
% filePath = [inputAQUA,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
% file_exist_input_AQUA = exist(filePath, 'file');
% 
% filePath = [outputFolder,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
% file_exist_output = exist(filePath, 'file');
% 
% if file_exist_input_TERRA ~= 2 || file_exist_input_AQUA ~= 2 || file_exist_output == 2
%     return
% end
% 
% for cellIdx = 1:size(RowCol,1)
%     Row_grid = RowCol(cellIdx,1); Col_grid = RowCol(cellIdx,2);
%          
%     inputTERRA = 'LST_MED_MOD11A1';
%     filePath = [inputTERRA,'/','ROW_',num2str(Row_grid),'_COL_',num2str(Col_grid),'.mat'];
%     file_exist_input_TERRA = exist(filePath, 'file');
%     
%     if file_exist_input_TERRA ~= 2 % Nothing to use
%         
%         lst_combined = single(NaN(noCells, noCells,1248));
%         
%     elseif file_exist_input_TERRA == 2        
%         
%         % Mosaic TERRA LST - 10:30 PM
%         lst_terra_mosasic = single(NaN(noCells*3, noCells*3,1248));
%         r = 1;
%         for Row = Row_grid-1:Row_grid+1
%             c = 1;
%             for Col = Col_grid-1:Col_grid+1
%                 filePath = [inputTERRA,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
%                 file_exist_input_TERRA = exist(filePath, 'file');
%                 
%                 if file_exist_input_TERRA == 2
%                     load(filePath); %'lst' at the grid
%                     
%                     for dateIdx = 1:size(date_list_selected,1)
%                         
%                         lst_daily = lst(:,:,dateIdx);
%                         if sum(~isnan(lst_daily(:))) > 0
%                             [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%                             lst_daily = reshape(lst_daily,noCells,noCells);
%                         end
%                         
%                         lst_terra_mosasic((r-1)*noCells+1:r*noCells,...
%                             (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
%                         
%                     end
%                     
%                 end
%                 c = c+1;
%             end
%             r = r+1;
%         end
%         
%         % Mosaic AQUA LST - 01:30 AM
%         lst_aqua_mosasic = single(NaN(noCells*3, noCells*3,1248));
%         r = 1;
%         for Row = Row_grid-1:Row_grid+1
%             c = 1;
%             for Col = Col_grid-1:Col_grid+1
%                 filePath = [inputAQUA,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
%                 file_exist_input_AQUA = exist(filePath, 'file');
%                 
%                 if file_exist_input_AQUA == 2
%                     load(filePath); %'lst' at the grid
%                     
%                     for dateIdx = 1:size(date_list_selected,1)
%                         
%                         lst_daily = lst(:,:,dateIdx);
%                         if sum(~isnan(lst_daily(:))) > 0
%                             [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%                             lst_daily = reshape(lst_daily,noCells,noCells);
%                         end
%                         
%                         lst_aqua_mosasic((r-1)*noCells+1:r*noCells,...
%                             (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
%                         
%                     end
%                     
%                 end
%                 c = c+1;
%             end
%             r = r+1;
%         end
%         
%         % Filling Aqua by Terra - Usually Terra > Aqua
%         for row = noCells+1:noCells*2 % 26 to 50
%             tic
%             
%             for col = noCells+1:noCells*2 % 26 to 50
%                 for dateIdx = 1:size(date_list_selected,1)
%                     if isnan(lst_aqua_mosasic(row,col,dateIdx)) == 1 &&...
%                             isnan(lst_terra_mosasic(row,col,dateIdx)) ~= 1
%                         
%                         meanAqua = NaN;meanTerra = NaN;
%                         interval_Aqua = 9999; interval_Terra = 9999;
%                         count = 0; err_count = 0;
%                         no_neigh = 3; % Starting boundary 7 x 7 = 49 grid cells
%                         while count == err_count
%                             
%                             if no_neigh > noCells
%                                 break
%                             end
%                             
%                             try
%                                 neighAqua = lst_aqua_mosasic(row-no_neigh:row+no_neigh,...
%                                     col-no_neigh:col+no_neigh,dateIdx);
%                                 meanAqua = nanmean(neighAqua(:));
%                                 [~,~,ci_Aqua,~] = ttest(neighAqua(:));
%                                 interval_Aqua = (ci_Aqua(2)-ci_Aqua(1))/2;
%                                 
%                                 neighTerra = lst_terra_mosasic(row-no_neigh:row+no_neigh,...
%                                     col-no_neigh:col+no_neigh,dateIdx);
%                                 meanTerra = nanmean(neighTerra(:));
%                                 [~,~,ci_Terra,~] = ttest(neighTerra(:));
%                                 interval_Terra = (ci_Terra(2)-ci_Terra(1))/2;
%                                 
%                                 if isnan(meanAqua) == 1 || isnan(meanTerra) == 1 ||...
%                                         isnan(interval_Aqua) == 1 || isnan(interval_Terra) == 1 ||...
%                                         interval_Aqua > 1 || interval_Terra > 1
%                                     
%                                     err_count = err_count + 1;
%                                     no_neigh = no_neigh + 1; % Increasing size of neighbour
%                                 end
%                                 
%                             catch MyErr
%                                 err_count = err_count + 1;
%                                 no_neigh = no_neigh + 1; % Increasing size of neighbour
%                             end
%                             count = count + 1;
%                             
%                         end
%                         
%                         if isnan(meanAqua) ~= 1 && isnan(meanTerra) ~= 1 &&...
%                                 isnan(interval_Aqua) ~= 1 && isnan(interval_Terra) ~= 1 &&...
%                                 interval_Aqua <= 1 && interval_Terra <= 1
%                             
%                             deltaTemp = meanTerra - meanAqua;
%                             
%                             lst_aqua_mosasic(row,col,dateIdx) =...
%                                 lst_terra_mosasic(row,col,dateIdx) - deltaTemp;
%                             
%                         end
%                         
%                     end
%                 end
%             end
%             toc
%         end
%         
%         lst_combined = lst_aqua_mosasic(noCells+1:noCells*2,noCells+1:noCells*2,:);
%         
%     end
%     
%     save_filename = [outputFolder,'/','ROW_',num2str(Row_grid),'_COL_',num2str(Col_grid),'.mat'];
%     save(save_filename,'lst_combined','-v7.3');
%     
% end
% 
% end