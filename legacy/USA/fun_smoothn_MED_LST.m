function fun_smoothn_MED_LST(RES,indices,all_stn_inform,outputFolder)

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

stnidx = indices(1,1);

ROW_stn = all_stn_inform{stnidx,6};
COL_stn = all_stn_inform{stnidx,7};

Row_start = ROW_stn - 1; Row_start(Row_start<1) = 1;
Row_end = ROW_stn + 1; Row_end(Row_end>101) = 101;

Col_start = COL_stn - 1; Col_start(Col_start<1) = 1;
Col_end = COL_stn + 1; Col_end(Col_end>233) = 233;

RowCol = []; % Indices of neighbours
for row = Row_start:Row_end
    for col = Col_start:Col_end
        RowCol = [RowCol;row,col];
    end
end

% Reading LST at grid where the station is
inputLST = 'LST_MED_linear_filled_daily';
filePath = [inputLST,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
file_exist_input = exist(filePath, 'file');

if file_exist_input ~= 2
    return
end

for cellIdx = 1:size(RowCol,1)
    Row_grid = RowCol(cellIdx,1); Col_grid = RowCol(cellIdx,2);
    
    % Mosaic combined LST
    lst_mosasic = single(NaN*ones(noCells*3, noCells*3,1248));
    r = 1;
    for Row = Row_grid-1:Row_grid+1
        c = 1;
        for Col = Col_grid-1:Col_grid+1
            filePath = [inputLST,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat']; % 'lst_combined'
            file_exist_input = exist(filePath, 'file');
            
            if file_exist_input == 2
                load(filePath); %'lst' at the grid
                
                for dateIdx = 1:size(date_list_selected,1)
                    
                    lst_daily = lst_linear_filled(:,:,dateIdx);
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
    
    % Smoothn combined LST
    warning('off','all')
    lst_mosasic = smoothn(lst_mosasic, 10^-6,'robust');
    lst_smoothn = lst_mosasic(noCells+1:noCells*2,noCells+1:noCells*2,:);    
    
    save_filename = [outputFolder,'/','ROW_',num2str(Row_grid),'_COL_',num2str(Col_grid),'.mat'];
    save(save_filename,'lst_smoothn','-v7.3');
    
end

end


% function fun_smoothn_MED_LST(RES,indices,all_stn_inform,outputFolder)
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
% stnidx = indices(1,1);
% 
% ROW_stn = all_stn_inform{stnidx,6};
% COL_stn = all_stn_inform{stnidx,7};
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
% inputLST = 'LST_MED_combined_daily';
% filePath = [inputLST,'/','ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
% file_exist_input = exist(filePath, 'file');
% 
% if file_exist_input ~= 2
%     return
% end
% 
% for cellIdx = 1:size(RowCol,1)
%     Row_grid = RowCol(cellIdx,1); Col_grid = RowCol(cellIdx,2);
%     
%     % Mosaic combined LST
%     lst_mosasic = single(NaN*ones(noCells*3, noCells*3,1248));
%     r = 1;
%     for Row = Row_grid-1:Row_grid+1
%         c = 1;
%         for Col = Col_grid-1:Col_grid+1
%             filePath = [inputLST,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat']; % 'lst_combined'
%             file_exist_input = exist(filePath, 'file');
%             
%             if file_exist_input == 2
%                 load(filePath); %'lst' at the grid
%                 
%                 for dateIdx = 1:size(date_list_selected,1)
%                     
%                     lst_daily = lst_combined(:,:,dateIdx);
%                     if sum(~isnan(lst_daily(:))) > 0
%                         [lst_daily,~,~] = deleteoutliers(lst_daily(:),0.05,1); % To remove outliers which is out of 95% confidence level
%                         lst_daily = reshape(lst_daily,noCells,noCells);
%                     end
%                     
%                     lst_mosasic((r-1)*noCells+1:r*noCells,...
%                         (c-1)*noCells+1:c*noCells,dateIdx) = lst_daily;
%                     
%                 end
%                 
%             end
%             c = c+1;
%         end
%         r = r+1;
%     end
%     
%     % Smoothn combined LST
%     lst_smoothn = single(NaN*ones(noCells,noCells,endInd-startInd+1));
%     k = 1;
%     for i = startInd:endInd
%         tic
%         
%         disp([num2str(k)]);
%         
%         tempLSTs = single(NaN*ones(noCells*3,noCells*3,3));
%         kk = 1;
%         for ii = k-1:k+1
%             if ii < 1 ii = 1; end
%             if ii > endInd-startInd+1 ii = endInd-startInd+1; end
%             tempLSTs(:,:,kk) = lst_mosasic(:,:,ii);
%             kk = kk+1;
%         end
%         warning('off','all')
%         tempLST = smoothn(tempLSTs,10^-6,'robust');
%         tempLST = tempLST(noCells+1:noCells*2,noCells+1:noCells*2,2);
%         
%         lst_smoothn(:,:,k) = single(tempLST);
%         
%         k = k+1;
%         
%         toc
%     end
%     
%     save_filename = [outputFolder,'/','ROW_',num2str(Row_grid),'_COL_',num2str(Col_grid),'.mat'];
%     save(save_filename,'lst_smoothn','-v7.3');
%     
% end
% 
% end