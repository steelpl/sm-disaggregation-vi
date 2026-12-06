% Scriped by : Seokhyeon Kim
% Date : 25-05-2016
% Matlab version : R2016a
% Objectives : to read and plot disaggragation results

clear; close all; clc;

minObs = 100;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
CNT = [];%'_USA'; % '_CONST', '_USA', or []
load(['Results_REMEDHUS_',RES,CNT,'.mat'])

load(['THETA_S_',RES,'.mat']) % 'maxSM_all': Saturation moisture

if isempty(CNT) == 1
    load('opt_decay_all.mat') % opt_decay_all
    load('opt_k_all.mat') % opt_k_all
    load('LP_coarse_all.mat') % LP_coarse_all
    load('maxFit_all.mat') %  maxFit_all  
    load('I_all.mat') % I_all
    
else    
    para_all.alpha = median(cell2mat(Dataset_all(:,19)),'omitnan');
    para_all.wsize = median(cell2mat(Dataset_all(:,20)),'omitnan');
    para_all.L = median(cell2mat(Dataset_all(:,22)),'omitnan');
    para_all.InterC = median(cell2mat(Dataset_all(:,36)),'omitnan');
    
%     para_all.alpha = nanmean(cell2mat(Dataset_all(:,19)));
%     para_all.wsize = round(nanmean(cell2mat(Dataset_all(:,20))));
%     para_all.L = nanmean(cell2mat(Dataset_all(:,22)));
%     para_all.InterC = nanmean(cell2mat(Dataset_all(:,36)));
    
end    

load('OBSTIME_COA_daily.mat')

fullPath = 'SM_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_coarse = ',var_name,';']); eval(['clear ',var_name,';']);

fullPath = 'NDVI_COA_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi_coa = ',var_name,';']); eval(['clear ',var_name,';']);

date_list = FUN_GenDateList(2009, 2011);
startDate = 20090101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

startDate_pro = 20100101;startDate_pro_idx = find(startDate_pro == date_list_selected(:,1)); % Start date of timeseries
endDate_pro = 20111231;endDate_pro_idx = find(endDate_pro == date_list_selected(:,1)); % End date of timeseries
noSteps = endDate_pro_idx - startDate_pro_idx + 1;

sz = 10;
for i = 1:size(Dataset_all,1)
    
    stn_name = Dataset_all{i, 3};
    
    ROW = Dataset_all{i, 1};
    COL = Dataset_all{i, 2};    
    
    % Grid date number    
    allData = Dataset_all{i, 34};
        
    insitu_sm = allData(:,2);        
    vi_fine = allData(:,6);        
    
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
    
    if isempty(CNT) == 1
        
        vi_coa_stn = vi_coa(ROW,COL,:);
        vi_coa_stn = vi_coa_stn(:);
        vi_coa_stn(1:startDate_pro_idx-1,:) = [];                 
        
        opt_decay =opt_decay_all(ROW, COL);
        opt_k = opt_k_all(ROW, COL);
        LP_coarse = LP_coarse_all(ROW, COL);
        I =  I_all(ROW, COL);
        maxFit = maxFit_all(ROW, COL);
        
        avgsm = fun_waSM(sm_coarse_raw_stn,opt_decay,opt_k);
        avgsm(1:startDate_pro_idx-1,:) = [];
        avgsm(isnan(sm_coarse_stn)) = NaN;
        
        avgsm_hat = LP_coarse*vi_coa_stn + I;
        avgsm_hat(isnan(sm_coarse_stn)) = NaN;
        
        figure('units','normalized','outerposition',[0 0 1 1]);
        
        subplot(4,1,1:2);
        p0 =  plot(data_datenum,sm_coarse_stn,'b-','Linewidth',1.5);
       
        hold on
        
        p1 = plot(data_datenum,vi_coa_stn,'g-','Linewidth',1.5);              
        
        hold off
        
        hleg2 = legend([p0,p1],...
            'Coarse SM',...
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
        p0 =  plot(data_datenum,avgsm,'b-','Linewidth',1.5);
       
        hold on
        
        p1 = plot(data_datenum,avgsm_hat,'g-','Linewidth',1.5);              
        
        hold off
        
        hleg2 = legend([p0,p1],...
            'RHS Eq.1',...
            ['LHS Eq.1 ( R^2 = ', num2str(maxFit,2),' )'],...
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
        
        ylabel(['SM (','m^3','/','m^3',')']);
        
%         set(h,'YLim',[-0.05 0.35],'YColor', 'k','YTick',0:0.1:0.3)
        set(findall(gcf,'-property','FontSize'),'FontSize',14)
        
        saveas(gcf,['Results_figures/','FIT_',RES,'_TS_',stn_name,CNT],'tif');
        
        close all
        
    else
        
        fullPath = [inputVI_COA,'\', 'ROW_',num2str(ROW),'_COL_',num2str(COL),'.mat'];
        load(fullPath); var_name = whos('-file',fullPath);
        var_name = var_name.name; eval(['vi_coa = ',var_name,';']); eval(['clear ',var_name,';']);
        vi_coa_stn = vi_coa_stn(:);
%         vi_coa(1:startDate_pro_idx-1,:) = [];        
        
        opt_decay = para_all.alpha;
        opt_k = para_all.wsize;
        LP_coarse = para_all.L;
        I = para_all.InterC;
        
        avgsm = fun_waSM(sm_coarse_raw_stn,opt_decay,opt_k);
%         avgsm(1:startDate_pro_idx-1,:) = [];
%         avgsm(isnan(sm_coarse_stn)) = NaN;
        
        avgsm_hat = LP_coarse*vi_coa_stn + I;
        
        SST = (avgsm - nanmean(avgsm));
        SST = nansum(SST.*SST);
        
        SSR = (avgsm - avgsm_hat);
        SSR = nansum(SSR.*SSR);
        
        maxFit = 1 - SSR/SST;
        
    end
    
    
    
    
end

