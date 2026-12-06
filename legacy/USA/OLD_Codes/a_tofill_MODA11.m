%% LPRM SM

clear; close all; clc;

inputLST = 'MODIS_LST_MED';

% To make the list of date from date to date
date_list = FUN_GenDateList(2010, 2020);

% Start date of timeseries
startDate = 20120801; % Input Start Date
startInd = find(startDate == date_list(:,1));

% End date of timeseries
endDate = 20151231; % Input End Date
endInd = find(endDate == date_list(:,1));

for i = startInd:endInd
    tic
    
    yyyymmdd = date_list(i,1);
    
    tempLSTs = single(NaN*ones(2525,5825,3));
    k = 1;
    for ii = i-1:i+1
        
        if date_list(ii,2) >= 100
            yyyyDoy = [num2str(date_list(ii,3)),num2str(date_list(ii,2))];
        elseif date_list(ii,2) < 100
            yyyyDoy = [num2str(date_list(ii,3)),'0',num2str(date_list(ii,2))];
        end        
        
        files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
        tempLST = NaN*ones(2525,5825);
        if isempty(files) ~=1
            
            files = dir([inputLST,'/*',yyyyDoy,'*','QC','*.tif']);
            tempQC = GRIDobj([inputLST,'/',files(1).name]); tempQC = tempQC.Z;            
            
            tempQC = dec2bin(tempQC,8);            
            tempQC12 = tempQC(:,1:2); tempQC12 = bin2dec(tempQC12);            
            tempQC34 = tempQC(:,3:4); tempQC34 = bin2dec(tempQC34);            
            
            qualChk = int8(zeros(size(tempQC,1),1));
            qualChk(tempQC12 == 0 & tempQC34 == 0) = 1; % good quality
            qualChk = reshape(qualChk, 2525, 5825);
            
            files = dir([inputLST,'/*',yyyyDoy,'*','LST','*.tif']);
            tempLST = GRIDobj([inputLST,'/',files(1).name]); tempLST = tempLST.Z;            
            tempLST(tempLST==0 | tempLST<7500 | tempLST>65535 | qualChk==0) = NaN;
            tempLST = tempLST*0.02;
            
        end
        
        tempLSTs(:,:,k) = tempLST;
        
        k = k+1;
    end
    warning('off','all')
    lst = smoothn(tempLSTs,'robust'); lst = lst(:,:,2);
    
    save_filename = ['MODIS_LST_MED_FILL\','MOD11A1_',num2str(yyyymmdd),'.mat'];
    save(save_filename,'lst','-v7.3');    
    
    toc
end