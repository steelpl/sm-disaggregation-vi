% Scriped by : Seokhyeon Kim
% Date : 17-05-2016
% Matlab version : R2016a
% Objectives : grid by grid determination of optimal size of moving window
% which provides maximum Pearson's R b/w SM and NDVI

clear; close all; clc;

outputFolder = 'Results_datasets';
minObs = 100; % minimum number of observations to calculate correlation coefficients
maxWsize = 100;

% (1) RS soil moisture
SM = 'LPRM'; % 'JAXA' or 'LPRM'

% (2) MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

% (3) VTCI
VTYP = []; % '_GRID', '_ALL', '_CC', '_INT', [];

% Loading datasets
load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')

fullPath = [SM, '_raw.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_rs = ',var_name,';']); eval(['clear ',var_name,';']);
sm_rs = sm_rs/100;

if isempty(VTYP) ~= 1
    fullPath = ['VTCI_',VI,VTYP,'_COA_simplest','.mat'];
    
else 
    fullPath = [VI,'_COA_smoothn_daily','.mat'];
    
end
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

alpha_all = single(NaN*ones(101,233));
L_all = single(NaN*ones(101,233));
Rsquared_all = single(NaN*ones(101,233));
for row = 1:101
    tic
    for col = 1:233
        
        if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
                tc(row, col) < 10 && wf(row, col) < 10
            
            rawData = sm_rs(row,col,:);rawData = rawData(:);            
            viData = vi(row,col,:);viData=viData(:);
            
            [opt_decay,opt_k,L,Rsquared,~] = fun_opt_K(10,viData,rawData,0);
            
            alpha_all(row,col) = opt_decay;
            L_all(row,col) = L;
            Rsquared_all(row,col) = Rsquared;
            
            disp(['alpha: ',num2str(opt_decay),...
                '   L: ',num2str(L),...
                '   R^2: ',num2str(Rsquared)])
            
        end
        
    end
    toc
end


if isempty(VTYP) ~= 1
    save_filename1 = [outputFolder,'\alpha_',SM,'_',VI,'_VTCI',VTYP,'_whole0.mat'];
    save_filename2 = [outputFolder,'\L_',SM,'_',VI,'_VTCI',VTYP,'_whole0.mat'];
    save_filename3 = [outputFolder,'\Rsquared_',SM,'_',VI,'_VTCI',VTYP,'_whole0.mat'];
    
else
    save_filename1 = [outputFolder,'\alpha_',SM,'_',VI,'_whole0.mat'];
    save_filename2 = [outputFolder,'\L_',SM,'_',VI,'_whole0.mat'];
    save_filename3 = [outputFolder,'\Rsquared_',SM,'_',VI,'_whole0.mat'];

end

save(save_filename1,'alpha_all','-v7.3');
save(save_filename2,'L_all','-v7.3');
save(save_filename3,'Rsquared_all','-v7.3');

% clear; close all; clc;
% 
% outputFolder = 'Results_datasets';
% minObs = 100; % minimum number of observations to calculate correlation coefficients
% maxWsize = 100;
% 
% % (1) RS soil moisture
% SM = 'LPRM'; % 'JAXA' or 'LPRM'
% 
% % (2) MODIS VI
% VI = 'NDVI'; % 'NDVI' or 'EVI'
% 
% % (3) VTCI
% VTYP = '_GRID'; % '_GRID', '_ALL', '_CC', '_INT', [];
% 
% % Loading datasets
% load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);
% 
%  load('Results_MED_LPRM_NDVI_MEM_VTCI_GRID_const10_1.mat')
% 
% fullPath = [SM, '_raw.mat'];
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['sm_rs = ',var_name,';']); eval(['clear ',var_name,';']);
% 
% if isempty(VTYP) ~= 1
%     fullPath = ['VTCI_',VI,VTYP,'_COA_simplest','.mat'];
%     
% else 
%     fullPath = [VI,'_COA_smoothn_daily','.mat'];
%     
% end
% load(fullPath); var_name = whos('-file',fullPath);
% var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);
% 
% % To make the list of date from date to date
% from_year = 2010; to_year = 2020;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% startDate = 20130101; startInd_pro = find(startDate == date_list_selected(:,1)); % Start date of processing
% endDate = 20151231; endInd_pro = find(endDate == date_list_selected(:,1)); % End date of processing
% 
% intersetingDate = 20140101; IntersInd = find(intersetingDate == date_list_selected(:,1)); % End date of processing
% 
% Rsquared_all = single(NaN*ones(101,233,maxWsize));
% % L_all = single(NaN*ones(101,233,maxWsize));
% % meanSM_all = single(NaN*ones(101,233,maxWsize));
% for row = 1:101
%     tic
%     for col = 1:233
%         
%         if coastline_map(row, col) == 1 &&...% 0: water, 1: in-land, 2: waterside
%                 tc(row, col) < 10 && wf(row, col) < 10
%             
%             for window_size = 1:maxWsize
% %                 if isnan(Rsquared_all(row,col,window_size)) == 1
%                     
%                     rawData = sm_rs(row,col,:);rawData = rawData(:);
%                     avgData = m_avg(rawData,window_size);
%                     %                 avgData = nanmoving_average(rawData,window_size,1);
%                     avgData = avgData(startInd_pro:endInd_pro,1);
%                     
%                     %                 viData = vi(row,col,:);viData = viData(:);
%                     %                 viData = m_avg(viData,window_size);
%                     %                 viData = viData(startInd_pro:endInd_pro,1);
%                     
%                     viData = vi(row,col,startInd_pro:endInd_pro);viData=viData(:);
%                     
%                     x = viData; y = avgData/100;
%                     %                 meanSM_all(row,col,window_size) = y(IntersInd,1);
%                     
%                     %             figure; whitebg([1 1 1]);
% %                     scatter(x,y,'ro')
% %                     hold on
%                     mdl = fitlm(x,y,'Intercept',false);
%                     Rsquared  = mdl.Rsquared.Adjusted;
%                     %                 tempValue  = mdl.RMSE
%                     Rsquared_all(row,col,window_size) = Rsquared;
%                     
%                     %             Slope = table2array(mdl.Coefficients(1,1));
%                     %             L_all(row,col,window_size) = Slope;
%                     
% %                     y_hat = predict(mdl,x);
% %                     [xx,ind] = sort(x);
% %                     h2 = plot(xx,y_hat(ind),'b--','linewidth',1);
% %                     h3 = plot(nanmean(x), nanmean(y), 'g+', 'Markersize',10,'linewidth',3);
% %                     hold off
%                     
%                     
% %                 end
%             end
%         end        
%     end
%     toc
% end
% 
% 
% if isempty(VTYP) ~= 1
%     save_filename1 = [outputFolder,'\Rsquared_',SM,'_',VI,'_VTCI',VTYP,'_all.mat'];
% %     save_filename2 = [outputFolder,'\L_',SM,'_',VI,'_VTCI',VTYP,'_new.mat'];
% %     save_filename3 = [outputFolder,'\meanSM_',SM,'_',VI,'_VTCI',VTYP,'_new.mat'];
%     
% else
%     save_filename1 = [outputFolder,'\Rsquared_',SM,'_',VI,'_all.mat'];
% %     save_filename2 = [outputFolder,'\L_',SM,'_',VI,'_new.mat'];
% %     save_filename3 = [outputFolder,'\meanSM_',SM,'_',VI,'_new.mat'];
% 
% end
% save(save_filename1,'Rsquared_all','-v7.3');
% % save(save_filename2,'L_all','-v7.3');
% % save(save_filename3,'meanSM_all','-v7.3');

