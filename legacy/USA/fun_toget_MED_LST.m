function fun_toget_MED_LST(i,st,RES,MODIS,outputFolder,non_completed)

warning('off','all')

fileName = non_completed{i, 1};

cellSizeCoarse = 0.25; % in degree

if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
    cellSizeFine = 0.002604344781574; % in degree
    
elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
    cellSizeFine = 0.01; % in degree
    
end

cellSizeRatio =cellSizeCoarse/cellSizeFine;
noCells = round(cellSizeRatio);

inputLST = ['MODIS_LST_',RES,'_',MODIS];

% Start/end date
date_list = FUN_GenDateList(2010, 2020);
startDate = 20120801; startInd = find(startDate == date_list(:,1));
endDate = 20151231; endInd = find(endDate == date_list(:,1));

filePath = [outputFolder,'/',fileName];
file_exist_output = exist(filePath, 'file');

if file_exist_output ~= 2 
    
    formatSpec = '%s %d %s %s';
    Details = textscan(fileName, formatSpec,'Delimiter', '_');
    Row = Details{1, 2};
    Col = char(Details{1,4});
    formatSpec = '%d %s';
    Col = textscan(Col, formatSpec,'Delimiter', '.');
    Col = Col{1, 1};
    
    startRow = (Row-1)*noCells+1; startCol = (Col-1)*noCells+1;
    k = 1;
    lst = single(NaN(noCells,noCells,endInd-startInd+1));
    for i = startInd:endInd
%         tic
        
        disp(['ROW_',num2str(Row),'_','COL_',num2str(Col),' - ',num2str(date_list(i,1))]); % yyyymmdd
        
        if date_list(i,2) >= 100
            yyyyDoy = [num2str(date_list(i,3)),num2str(date_list(i,2))];
        elseif date_list(i,2) < 100
            yyyyDoy = [num2str(date_list(i,3)),'0',num2str(date_list(i,2))];
        end
        
        files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);        
        if isempty(files) ~=1
            
            files = dir([inputLST,'/*',yyyyDoy,'*','QC','*.tif']);
            tempQC = imread([inputLST,'/',files(1).name]); 
            tempQC = tempQC(startRow:startRow+noCells-1,...
                startCol:startCol+noCells-1);
            
            tempQC = dec2bin(tempQC,8);
            tempQC_MAN = tempQC(:,7:8); tempQC_MAN = bin2dec(tempQC_MAN);
            tempQC_DQ = tempQC(:,5:6); tempQC_DQ = bin2dec(tempQC_DQ);
            
            qualChk = int8(zeros(size(tempQC,1),1));            
            qualChk(tempQC_MAN == 0 & tempQC_DQ == 0) = 1; % good quality
            if sum(qualChk(:)) > 0
                qualChk = reshape(qualChk, noCells, noCells);
                
                files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
                tempLST = imread([inputLST,'/',files(1).name]); 
                tempLST = tempLST(startRow:startRow+noCells-1,...
                    startCol:startCol+noCells-1);
                
                tempLST(tempLST==0 | tempLST<7500 | tempLST>65535 | qualChk==0) = NaN;
                tempLST = single(tempLST);
                tempLST = tempLST*0.02;
                
                lst(:,:,k) = tempLST;
            end
        end
        k = k+1;
%         toc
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