function fun_toget_COA_LST(st,RES,MODIS,indices,all_stn_inform,outputFolder)

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);

cellSizeCoarse = 0.25; % in degree

if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
    cellSizeFine = 0.002604344781574; % in degree
elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
    cellSizeFine = 0.01; % in degree
end

cellSizeRatio =cellSizeCoarse/cellSizeFine;
noCells = round(cellSizeRatio);

stnidx = indices(1,1);

Row_stn = all_stn_inform{stnidx,6};
Col_stn = all_stn_inform{stnidx,7};

Row_start = Row_stn - 1; Row_start(Row_start<1) = 1;
Row_end = Row_stn + 1; Row_end(Row_end>101) = 101;

Col_start = Col_stn - 1; Col_start(Col_start<1) = 1;
Col_end = Col_stn + 1; Col_end(Col_end>233) = 233;

RowCol = [];
for row = Row_start:Row_end
    for col = Col_start:Col_end
        RowCol = [RowCol;row,col];
    end
end

% (1) Reading fine VI at grid where the station is

inputLST = ['MODIS_LST_',RES,'_',MODIS];

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

% Start date of timeseries
startDate = 20120801; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20151231; % Input End Date
endInd = find(endDate == date_list(:,1));

for cellIdx = 1:size(RowCol,1)
    
    Row = RowCol(cellIdx,1); Col = RowCol(cellIdx,2);
    
    filePath = [outputFolder,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
    file_exist_output = exist(filePath, 'file');
    
    tc_at = tc(Row, Col);
    wf_at = wf(Row, Col);
    coastline_map_at = coastline_map(Row, Col);
    
    if file_exist_output ~= 2 && tc_at < 10 && wf_at < 10 && coastline_map_at == 1
        
        startRow = (Row-1)*noCells+1; startCol = (Col-1)*noCells+1;
        k = 1;
        lst = single(NaN*ones(noCells,noCells,endInd-startInd+1));
        for i = startInd:endInd
            
            disp(['ROW_',num2str(Row),'_','COL_',num2str(Col),' - ',num2str(date_list(i,1))]); % yyyymmdd
            
            if date_list(i,2) >= 100
                yyyyDoy = [num2str(date_list(i,3)),num2str(date_list(i,2))];
            elseif date_list(i,2) < 100
                yyyyDoy = [num2str(date_list(i,3)),'0',num2str(date_list(i,2))];
            end
            
            files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
            tempLST = NaN*ones(noCells,noCells);
            if isempty(files) ~=1
                
                files = dir([inputLST,'/*',yyyyDoy,'*','QC','*.tif']);
                tempQC = GRIDobj([inputLST,'/',files(1).name]); tempQC = tempQC.Z;
                tempQC = tempQC(startRow:startRow+noCells-1,...
                    startCol:startCol+noCells-1);
                
                tempQC = dec2bin(tempQC,8);
                tempQC12 = tempQC(:,1:2); tempQC12 = bin2dec(tempQC12);
                tempQC34 = tempQC(:,3:4); tempQC34 = bin2dec(tempQC34);
                
                qualChk = int8(zeros(size(tempQC,1),1));
                qualChk(tempQC12 == 0 & tempQC34 == 0) = 1; % good quality
                qualChk = reshape(qualChk, noCells, noCells);
                
                files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
                tempLST = GRIDobj([inputLST,'/',files(1).name]); tempLST = tempLST.Z;
                tempLST = tempLST(startRow:startRow+noCells-1,...
                    startCol:startCol+noCells-1);
                
                tempLST(tempLST==0 | tempLST<7500 | tempLST>65535 | qualChk==0) = NaN;
                tempLST = tempLST*0.02;
            end
            
            lst(:,:,k) = single(tempLST);
            
            k = k+1;
            
        end
        
        startR = Row - 1; startR(startR<1) = 1;
        endR = Row + 1; endR(endR>101) = 101;
        
        startC = Col - 1; startC(startC<1) = 1;
        endC = Col + 1; endC(endC>233) = 233;
        
        st_at = st(startR:endR, startC:endC, :); st_at = st_at(:);
        maxSt_at = max(st_at); minSt_at = min(st_at);
        
        lst(lst < minSt_at | lst > maxSt_at) = NaN;
        
        save_filename = [outputFolder,'/','ROW_',num2str(Row),'_COL_',num2str(Col),'.mat'];
        save(save_filename,'lst','-v7.3');
        
    end
end

end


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