% Scriped by : Seokhyeon Kim
% Date : 25-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

minObs = 100;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
VI = 'NDVI'; % Vagetation index to handle
CNT = [];%'_CONST';%'_CONST';% '_CONST'; % '_CONST' or []

load(['THETA_S_',RES,'.mat']) % 'maxSM_all': Saturation moisture

if isempty(CNT) == 1
    inputPara = [VI,'_PARA'];
    
else
    load(['Results_',RES,'.mat']) % Dataset_all
    para_all.alpha = median(cell2mat(Dataset_all(:,19)),'omitnan');
    para_all.wsize = median(cell2mat(Dataset_all(:,20)),'omitnan');
    para_all.L = median(cell2mat(Dataset_all(:,22)),'omitnan');
    para_all.InterC = median(cell2mat(Dataset_all(:,36)),'omitnan');
    
%     para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
%     para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));
%     para_all.L = nanmean(cell2mat(Dataset_all(:,22)));
%     para_all.InterC = nanmean(cell2mat(Dataset_all(:,36)));
    
end    

inputVI = [VI,'_',RES];
inputVI_COA = [VI,'_COA'];
inputSM = ['SM_',RES,'_',VI,CNT]; % output folder

load('IN_SITU_STN_INFORMATION.mat')
% station_indices_coa = cell2mat(inform_stn_all(:,7:8));
% station_indices_coa = unique(station_indices_coa,'rows');

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'MED') == 1
    cellSizeTobe = 0.05; % in degree
    rn = 9; cn  = 10;
    station_indices = cell2mat(inform_stn_all(:,9:10));
    
elseif strcmp(RES,'FINE') == 1
    cellSizeTobe = 0.01; % in degree
    rn = 11; cn  = 12;
    station_indices = cell2mat(inform_stn_all(:,11:12));
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);
station_indices = unique(station_indices,'rows');

a = 24.25; b = 49.50; % Latitude boundary
c = -125.00; d = -66.75; % Longitude boundary

ROW_start = (90-b)/0.25+1; ROW_end = (90-a)/0.25;
COL_start = (180+c)/0.25+1; COL_end = (180+d)/0.25;

load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(ROW_start:ROW_end, COL_start:COL_end);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(ROW_start:ROW_end, COL_start:COL_end);

load('OBSTIME_COA_daily.mat')

fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

Networks_all = {};
for stationIdx = 1:size(station_indices,1)
           
    row = station_indices(stationIdx,1);
    col = station_indices(stationIdx,2);
    
    maxSM_stn1 = maxSM_all(row,col); % from pre-calculated table
    
    stnIdxOri = find(row == cell2mat(inform_stn_all(:,rn)) &...
        col == cell2mat(inform_stn_all(:,cn)));
    
    stn_name = inform_stn_all{stnIdxOri,2};
    
    ROW = inform_stn_all{stnIdxOri,7};
    COL = inform_stn_all{stnIdxOri,8};
    
    tc_stn = tc(ROW,COL);
    wf_stn = wf(ROW,COL);
    
    % Grid date number
    data_datenum = obstime_crop(ROW,COL,:);
    data_datenum = data_datenum(:);
    
    if isnan(data_datenum(1,1)) == 1
        data_datenum(1,1) = datenum(num2str(startDate),'yyyymmdd');        
        
    end
    
    if isnan(data_datenum(end,1)) == 1
        data_datenum(end,1) = datenum(num2str(endDate),'yyyymmdd');        
        
    end
    
    nanx = isnan(data_datenum);
    t = 1:numel(data_datenum);
    data_datenum(nanx) = interp1(t(~nanx), data_datenum(~nanx), t(nanx));    
    data_datenum(1:startDate_pro_idx-1,:) = [];
    
    sm_coarse_stn = sm_coarse(ROW, COL,:); sm_coarse_stn = sm_coarse_stn(:);
    sm_coarse_raw_stn = sm_coarse_stn;
    sm_coarse_stn(1:startDate_pro_idx-1,:) = [];
    
    fullPath = [inputVI,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
    load(fullPath); var_name = whos('-file',fullPath);
    var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);
    vi_fine(:,:,1:startDate_pro_idx-1) = [];
    
    if isempty(CNT) == 1
        load([inputPara,'\ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat']); % 'para_all'
                
        fullPath = [inputVI_COA,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vi_coa = ',var_name,';']); eval(['clear ',var_name,';']);
        vi_coa = vi_coa(:);
        vi_coa(1:startDate_pro_idx-1,:) = [];        
        
        opt_decay = para_all.alpha;
        opt_k = para_all.wsize;
        LP_coarse = para_all.L;
        I = para_all.InterC;
        maxFit = para_all.maxFit;
        
        avgsm = fun_waSM(sm_coarse_raw_stn,opt_decay,opt_k);
        avgsm(1:startDate_pro_idx-1,:) = [];
        avgsm(isnan(sm_coarse_stn)) = NaN;
        
        avgsm_hat = LP_coarse*vi_coa + I;
        avgsm_hat(isnan(sm_coarse_stn)) = NaN;
        
        figure('units','normalized','outerposition',[0 0 1 1]);
        
        subplot(4,1,1:2);
        p0 =  plot(data_datenum,sm_coarse_stn,'b-','Linewidth',1.5);
       
        hold on
        
        p1 = plot(data_datenum,vi_coa,'g-','Linewidth',1.5);              
        
        hold off
        
        hleg2 = legend([p0,p1],...
            'CCI SM',...
            'Coarse NDVI',...
            'Location','northeast',...
            'Orientation','horizontal');
        
%         set(hleg2,'Interpreter','none')
        
        title(stn_name, 'interpreter','none');
        
        Dates = [20100101;20100701;20110101;20110701;20111231];
        xData = [];
        for i = 1:size(Dates,1)
            xData = [xData;datenum(num2str(Dates(i,1)),'yyyymmdd')];
            
        end
        %     xData = linspace(Date_partial(1,1), Date_partial(end,1),5);
        
        xData = double(xData);
        set(gca,'XTick',xData);
        set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
        h = gca;
        set(h,'xLim',[xData(1,1) xData(end,1)])
        
        %     axis tight
        
        ylabel(['SM (','m^3','/','m^3',')',' / ', 'NDVI']);
        
         set(h,'YLim',[-0.05 0.85],'YColor', 'k','YTick',0:0.2:0.8)
        set(findall(gcf,'-property','FontSize'),'FontSize',14)
        
        %     saveas(gcf,['Results_figures/',RES,'_TS_',stn_name,CNT],'tif');
        
        
        subplot(4,1,3:4);
        p0 =  plot(data_datenum,avgsm,'b--','Linewidth',1.5);
       
        hold on
        
        p1 = plot(data_datenum,avgsm_hat,'g--','Linewidth',1.5);              
        
        hold off
        
        hleg2 = legend([p0,p1],...
            'Smoothed SM',...
            ['Scaled NDVI ( R^2 = ', num2str(maxFit,2),' )'],...
            'Location','northeast',...
            'Orientation','horizontal');
        
%         set(hleg2,'Interpreter','none')
        
%         title(stn_name, 'interpreter','none');
        
        Dates = [20100101;20100701;20110101;20110701;20111231];
        xData = [];
        for i = 1:size(Dates,1)
            xData = [xData;datenum(num2str(Dates(i,1)),'yyyymmdd')];
            
        end
        %     xData = linspace(Date_partial(1,1), Date_partial(end,1),5);
        
        xData = double(xData);
        set(gca,'XTick',xData);
        set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
        h = gca;
        set(h,'xLim',[xData(1,1) xData(end,1)])
        
        %     axis tight
        
        ylabel(['SM (','m^3','/','m^3',')',' / ', 'NDVI']);
        
%         set(h,'YLim',[-0.05 0.35],'YColor', 'k','YTick',0:0.1:0.3)
        set(findall(gcf,'-property','FontSize'),'FontSize',14)
        
        saveas(gcf,['Results_figures/','FIT_',RES,'_TS_',stn_name,CNT],'tif');
        
        close all
        
    else
        
        fullPath = [inputVI_COA,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vi_coa = ',var_name,';']); eval(['clear ',var_name,';']);
        vi_coa = vi_coa(:);
%         vi_coa(1:startDate_pro_idx-1,:) = [];        
        
        opt_decay = para_all.alpha;
        opt_k = para_all.wsize;
        LP_coarse = para_all.L;
        I = para_all.InterC;
        
        avgsm = fun_waSM(sm_coarse_raw_stn,opt_decay,opt_k);
%         avgsm(1:startDate_pro_idx-1,:) = [];
%         avgsm(isnan(sm_coarse_stn)) = NaN;
        
        avgsm_hat = LP_coarse*vi_coa + I;
        
        SST = (avgsm - nanmean(avgsm));
        SST = nansum(SST.*SST);
        
        SSR = (avgsm - avgsm_hat);
        SSR = nansum(SSR.*SSR);
        
        maxFit = 1 - SSR/SST;
        
    end
    
    
    
    
end

