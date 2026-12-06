% Scriped by : Seokhyeon Kim
% Date : 18-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';

% RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% MODIS VI
VI = 'EVI'; % 'NDVI' or 'EVI'

% VTCI
VTYP = []; % '_GRID', '_ALL', '_CC', '_INT', [];

% k type
kconst =50;
KTYP = ['_const',num2str(kconst)]; % '_absmax', '_max', ['_const',num2str(kconst)]

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

if strcmp(KTYP,['_const',num2str(kconst)]) == 1
    K = single(kconst*ones(101,233));
    K(coastline_map ~= 1 | tc >= 10 | wf >= 10) = NaN;
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\K_',SM,'_',VI,'_VTCI',VTYP,KTYP,'.mat'];
    else
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,'.mat'];
    end
    save(save_filename,'K','-v7.3');
    
    
    if isempty(VTYP) ~= 1
        load([outputFolder,'/','R_',SM,'_',VI,'_VTCI',VTYP,'.mat']);
    else
        load([outputFolder,'/','R_',SM,'_',VI,'.mat']);
    end
    
    % To make the list of date from date to date
    date_list = FUN_GenDateList(2010, 2020);
    
    startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    
    startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
    endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing
    
    R_smooth = single(NaN*ones(size(R_all)));    
    for row = 1:101
        tic
        for col = 1:233
            
            tempR = R_all(row, col, :); tempR = tempR(:);
            no_non_nans = sum(~isnan(tempR)); 
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                    no_non_nans ~= 0 && tc(row, col) < 10 && wf(row, col) < 10
                
                smoothR = smooth(tempR,0.2,'rloess');
                R_smooth(row,col,:) = smoothR;                
                
            end
        end % loop over col
        toc
    end % loop row    
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_VTCI',VTYP,'_smooth','.mat'];
        save(save_filename,'R_smooth','-v7.3');        
        
    else        
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_smooth','.mat'];
        save(save_filename,'R_smooth','-v7.3');
        
    end   
    
else
    
    if isempty(VTYP) ~= 1
        load([outputFolder,'/','R_',SM,'_',VI,'_VTCI',VTYP,'.mat']);
    else
        load([outputFolder,'/','R_',SM,'_',VI,'.mat']);
    end
    
    % To make the list of date from date to date
    date_list = FUN_GenDateList(2010, 2020);
    
    startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
    endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
    date_list_selected = date_list(startInd:endInd,:);
    
    startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
    endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing    
    
    R_smooth = single(NaN*ones(size(R_all)));
    K = single(NaN*ones(101,233));
    for row = 1:101
        tic
        for col = 1:233
            
            tempR = R_all(row, col, :); tempR = tempR(:);
            no_non_nans = ~isnan(tempR); no_non_nans = sum(no_non_nans);
            if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                    no_non_nans ~= 0 && tc(row, col) < 10 && wf(row, col) < 10
                
                smoothR = smooth(tempR,0.4,'rloess');
                R_smooth(row,col,:) = smoothR;
                
                if strcmp(KTYP,'_absmax') == 1
                    
                    [ps, vs] = findinflections(0, smoothR);
                    temppvs = [[ps;vs],[abs(smoothR(ps));abs(smoothR(vs))]];
                    [~,maxIdx] = max(temppvs(:,2));
                    
                    if isempty(maxIdx) ~= 1
                        K(row,col) = temppvs(maxIdx,1);
                    else
                        K(row,col) = NaN;
                    end
                    
                elseif strcmp(KTYP,'_max') == 1
                    [ps, ~] = findinflections(0, smoothR);
                    temppvs = [ps,smoothR(ps)];
                    [tempMax,maxIdx] = max(temppvs(:,2));                    
                    
                    [RR,II] = max(smoothR);     
                    
                    if isempty(maxIdx) ~= 1 && round(tempMax,4) == round(RR,4)
                        tempK = temppvs(maxIdx,1);
                    else
                        tempK = 9999;
%                     elseif isempty(maxIdx) == 1 %&& RR > 0
%                         tempK = 9999;
%                     elseif isempty(maxIdx) ~= 1 && RR > 0 && RR > tempMax
%                         tempK = II;
                    end   
                    
%                     if smoothR(tempK) > 0
                        K(row,col) = tempK;
%                     end
                end
            end
        end % loop over col
        toc
    end % loop row
    
    tempKmean = K(:); tempKmean(tempKmean == 9999) = NaN;
    tempKmean = nanmean(tempKmean);
    
    K(K == 9999) = round(tempKmean);
    
    if isempty(VTYP) ~= 1
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_VTCI',VTYP,'_smooth','.mat'];
        save(save_filename,'R_smooth','-v7.3');
        
        save_filename = [outputFolder,'\K_',SM,'_',VI,'_VTCI',VTYP,KTYP,'.mat'];
        save(save_filename,'K','-v7.3');
        
    else
        save_filename = [outputFolder,'\R_',SM,'_',VI,'_smooth','.mat'];
        save(save_filename,'R_smooth','-v7.3');
        
        save_filename = [outputFolder,'\K_',SM,'_',VI,KTYP,'.mat'];
        save(save_filename,'K','-v7.3');
    end
    
end