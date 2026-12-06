function fun_toget_MED_LST_LPRM(i,LPRM_lst,RES,...
    inputFolder, outputFolder,non_completed)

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

LPRM_lst_stn = LPRM_lst(Row_stn, Col_stn, :); LPRM_lst_stn = LPRM_lst_stn(:);
% [LPRM_lst_stn,~,~] = deleteoutliers(LPRM_lst_stn(:),0.05,1); 

% Reading fine VI at grid where the station is
filePath = [inputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
file_exist_input = exist(filePath, 'file');

filePath = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
file_exist_output = exist(filePath, 'file');

if file_exist_input ~= 2 || file_exist_output == 2
    return
end

filePath = [inputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
load(filePath); %'lst_neigh_filled' at the grid

lst_linear_filled = lst_combined;
% lst_linear_filled = lst_neigh_filled;
for dateIdx = 1:size(date_list_selected,1)
    tic
    if isnan(LPRM_lst_stn(dateIdx,1)) ~= 1
        
        lst_daily = lst_combined(:,:,dateIdx);
        if sum(~isnan(lst_daily(:))) > 0
            [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
            lst_daily = reshape(lst_daily,noCells,noCells);
        end
        
        try
            lst_daily = knnimpute(lst_daily);
        catch
        end
        
        lst_linear_filled_daily = single(NaN(size(lst_daily)));
        for row = 1:noCells
            for col = 1:noCells
                if isnan(lst_daily(row,col)) == 1 && isnan(LPRM_lst_stn(dateIdx,1)) ~= 1
                    
                    row_start = row - 1; row_start(row_start<1) = 1;
                    row_end = row + 1; row_end(row_end>noCells) = noCells;
                    
                    col_start = col - 1; col_start(col_start<1) = 1;
                    col_end = col + 1; col_end(col_end>noCells) = noCells;
                    
                    dataNeigh = [];
                    for i = row_start:row_end
                        for j = col_start:col_end
                            MODIS_lst_grid = lst_combined(i, j, :); MODIS_lst_grid = MODIS_lst_grid(:);
                            
                            tempMonth = date_list_selected(dateIdx,5);
                            tempMonth_before = tempMonth - 1; tempMonth_before(tempMonth_before == 0) = 12;
                            tempMonth_after = tempMonth + 1; tempMonth_after(tempMonth_after == 13) = 1;
                            
                            tempIdx = find(tempMonth_before == allMonths |...
                                tempMonth == allMonths | tempMonth_after == allMonths);
                            
                            dataNeigh = [dataNeigh;[LPRM_lst_stn(tempIdx,1),MODIS_lst_grid(tempIdx,1)]];
                            
                        end
                    end
                    
                    try
                        
                        mdl = fitlm(dataNeigh(:,1),dataNeigh(:,2),'linear','RobustOpts','on'); % predictor, response      
                        
                        % ---------- for test plotting
%                         Intercept  = table2array(mdl.Coefficients(1,1)); % Intercept
%                         Slope = table2array(mdl.Coefficients(2,1)); % Slope
%                         
%                         LST_hat = Intercept+Slope*LPRM_lst_stn(tempIdx,1);
%                         plot(dataNeigh(:,1),dataNeigh(:,2), 'k+');
%                         hold on
%                         plot(LPRM_lst_stn(tempIdx,1), LST_hat, 'b-');
%                         plot([250 310],[250 310], 'r--');
%                         hold off
%                         xlim([250, 310]); ylim([250, 310]);
%                         axis square
%                         xlabel('LPRM LST');
%                         ylabel('MODIS LST');
%                         
%                         close all
                        % ---------------------------------------
                        
                        lst_linear_filled_daily(row,col) = predict(mdl,LPRM_lst_stn(dateIdx,1));
                    catch
                    end
                    
                end
            end
        end
        
        % Bias correction of filled values        
        Bias = nanmean(lst_daily(:)) - nanmean(lst_linear_filled_daily(:));
        if isnan(nanmean(lst_daily(:))) ~= 1 &&  isnan(nanmean(lst_linear_filled_daily(:))) ~= 1
            lst_linear_filled_daily = lst_linear_filled_daily + Bias;
            
            tmp = cat(3,lst_linear_filled_daily,lst_daily);
            lst_linear_filled_daily = nansum(tmp,3);
        elseif isnan(nanmean(lst_daily(:))) ~= 1 &&  isnan(nanmean(lst_linear_filled_daily(:))) == 1
            lst_linear_filled_daily = lst_daily;
        end
        
        try
            [lst_linear_filled_daily,~,~] = deleteoutliers(lst_linear_filled_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
            lst_linear_filled_daily = reshape(lst_linear_filled_daily,noCells,noCells);
        catch
        end      
        
%         subplot(2,1,1);
%         imagesc(lst_daily)
%         colorbar
%         axis square
%         title('Raw')
%         
%         subplot(2,1,2);
%         imagesc(lst_linear_filled_daily)
%         colorbar
%         axis square
%         title('Filled')
%         
%         close all
        
        lst_linear_filled(:,:,dateIdx) = lst_linear_filled_daily;
        
    end
    toc
end

save_filename = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
save(save_filename,'lst_linear_filled','-v7.3');

end

% function fun_toget_MED_LST_linear(LPRM_lst,RES,indices,all_stn_inform,outputFolder)
% 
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
% allMonths = date_list_selected(:,5);
% 
% stnidx = indices(1,1);
% 
% Row_stn = all_stn_inform{stnidx,6};
% Col_stn = all_stn_inform{stnidx,7};
% 
% LPRM_lst_stn = LPRM_lst(Row_stn, Col_stn, :); LPRM_lst_stn = LPRM_lst_stn(:);
% % [LPRM_lst_stn,~,~] = deleteoutliers(LPRM_lst_stn(:),0.05,1); 
% 
% % Reading fine VI at grid where the station is
% inputLST = 'LST_MED_filled_daily';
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
% load(filePath); %'lst_filled' at the grid
% 
% % Coefficients = [];
% % for row = 1:noCells
% %     tic
% %     for col = 1:noCells
% %         Lidx = sub2ind([noCells, noCells], row, col);
% %         
% %         wholeData_grid = lst_filled(row, col, :); wholeData_grid = wholeData_grid(:);
% %         
% %         mdl = fitlm(LPRM_lst_stn,wholeData_grid,'linear','RobustOpts','on'); % predictor, response
% %         Intercept  = table2array(mdl.Coefficients(1,1)); % Intercept
% %         Slope = table2array(mdl.Coefficients(2,1)); % Slope
% %         
% %         Coefficients = [Coefficients;Lidx,Intercept, Slope];
% %     end
% %     toc
% % end
% 
% lst_linear_filled = lst_filled;
% for dateIdx = 1:size(date_list_selected,1)
%     tic
%     if isnan(LPRM_lst_stn(dateIdx,1)) ~= 1
%         
%         lst_daily = lst_filled(:,:,dateIdx);
%         if sum(~isnan(lst_daily(:))) > 0
%             [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%             lst_daily = reshape(lst_daily,noCells,noCells);
%         end
%         
%         lst_linear_filled_daily = lst_daily;
%         for row = 1:noCells
%             for col = 1:noCells
%                 if isnan(lst_daily(row,col)) == 1
%                     
%                     wholeData_grid = lst_filled(row, col, :); wholeData_grid = wholeData_grid(:);
%                     
%                     tempMonth = date_list_selected(dateIdx,5);
%                     tempMonth_before = tempMonth - 1; tempMonth_before(tempMonth_before == 0) = 12;
%                     tempMonth_after = tempMonth + 1; tempMonth_after(tempMonth_after == 13) = 1;
%                     
%                     tempIdx = find(tempMonth_before == allMonths |...
%                         tempMonth == allMonths | tempMonth_after == allMonths);
%                     
%                     warning('off','all')
%                     mdl = fitlm(LPRM_lst_stn(tempIdx,1),wholeData_grid(tempIdx,1));%,'linear','RobustOpts','on'); % predictor, response
%                     Intercept  = table2array(mdl.Coefficients(1,1)); % Intercept
%                     Slope = table2array(mdl.Coefficients(2,1)); % Slope
%                     
% %                     LST_hat = Intercept+Slope*LPRM_lst_stn(tempIdx,1);
% %                     plot(LPRM_lst_stn(tempIdx,1), wholeData_grid(tempIdx,1), 'k+');
% %                     hold on
% %                     plot(LPRM_lst_stn(tempIdx,1), LST_hat, 'b-');
% %                     plot([250 310],[250 310], 'r--');
% %                     hold off
% %                     xlim([250, 310]); ylim([250, 310]);
% %                     axis square
% %                     xlabel('LPRM LST');
% %                     ylabel('MODIS LST');
% %                     
% %                     close all
%                     
%                     lst_linear_filled_daily(row,col) = Intercept + Slope*LPRM_lst_stn(dateIdx,1);
%                     
%                 end
%             end
%         end
% %         subplot(2,1,1);
% %         imagesc(lst_daily)
% %         colorbar
% %         axis square
% %         title('Raw')
% %         
% %         subplot(2,1,2);
% %         imagesc(lst_linear_filled_daily)
% %         colorbar
% %         axis square
% %         title('Filled')
% %         
% %         close all
%         
%         if sum(~isnan(lst_linear_filled_daily(:))) > 0
%             [lst_linear_filled_daily,~,~] = deleteoutliers(lst_linear_filled_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%             lst_linear_filled_daily = reshape(lst_linear_filled_daily,noCells,noCells);
%         end
%         
%         lst_linear_filled(:,:,dateIdx) = lst_linear_filled_daily;
%         
%     end
%     toc
% end
% 
% save_filename = [outputFolder,'/','ROW_',num2str(Row_stn),'_COL_',num2str(Col_stn),'.mat'];
% save(save_filename,'lst_linear_filled','-v7.3');
% 
% end