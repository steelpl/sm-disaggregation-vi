% Scriped by : Seokhyeon Kim
% Date : 16-06-2015
% Matlab version : R2014b
% Objectives : To make combined matrices

clear; close all; clc;

load('MODIS_lst_combined.mat'); % 'lst_linear_filled'

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);  % 0: water, 1: in-land, 2: waterside
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

nanMap = single(ones(101,233));
nanMap(coastline_map == 0) = NaN;
nanMap = repmat(nanMap,[1,1,1248]);

lst_smoothn = smoothn(lst_combined,10^-6,'robust');
lst_smoothn(isnan(nanMap)) = NaN;

saveFileName = 'MODIS_lst_smoothn_simplest.mat';
save(saveFileName,'lst_smoothn','-v7.3');

% LPRM_od6_mean = nanmean(LPRM_od6,3);
% saveFileName = [saveName,'_mean.mat'];    
% save(saveFileName,'LPRM_od6_mean','-v7.3');    
% test = LPRM_od6(50,169,:); test = test(:);
% figure;plot(test);


% clear; close all; clc;
% 
% load('MODIS_lst_combined.mat'); % 'lst_combined'
% 
% % To make the list of date from date to date
% from_year = 2010; to_year = 2020;
% date_list = FUN_GenDateList(from_year, to_year);
% 
% % Start date of timeseries
% startDate = 20120801; % Input Start Date
% startInd = find(startDate == date_list(:,1));
% 
% % End date of timeseries
% endDate = 20151231; % Input End Date
% endInd = find(endDate == date_list(:,1));
% 
% load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);  % 0: water, 1: in-land, 2: waterside
% load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
% tc = tc(163:263,221:453);
% load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
% wf = wf(163:263,221:453);
% 
% lst_smoothn = single(NaN*ones(101,233,endInd-startInd+1));
% k = 1;
% for i = startInd:endInd
%     tic
%     
%     disp([num2str(k),'  /  ', num2str(endInd-startInd+1)]);
%     
%     tempLSTs = single(NaN*ones(101,233,3));
%     kk = 1;
%     for ii = k-1:k+1
%         if ii < 1 ii = 1; end
%         if ii > endInd-startInd+1 ii = endInd-startInd+1; end
%         tempLSTs(:,:,kk) = lst_combined(:,:,ii);
%         kk = kk+1;
%     end
%     warning('off','all')
%     tempLST = smoothn(tempLSTs,10^-6,'robust'); tempLST = tempLST(:,:,2);
%     
%     tempLST(coastline_map ~=1 | tc > 10 | wf > 10) = NaN;
%     lst_smoothn(:,:,k) = single(tempLST);    
%     
% %     subplot(1,2,1);
% %     imagesc(tempLSTs(:,:,2))
% %     colorbar
% %     axis square
% %     title('Combined LST')
% %     
% %     subplot(1,2,2);
% %     imagesc(tempLST)
% %     colorbar
% %     axis square
% %     title('Smoothn MODIS LST')
%     
%     k = k+1;
%     
%     toc
% end
% 
% saveFileName = 'MODIS_lst_smoothn.mat';
% save(saveFileName,'lst_smoothn','-v7.3');
% 
% % LPRM_od6_mean = nanmean(LPRM_od6,3);
% % saveFileName = [saveName,'_mean.mat'];    
% % save(saveFileName,'LPRM_od6_mean','-v7.3');    
% % test = LPRM_od6(50,169,:); test = test(:);
% % figure;plot(test);
% 
% 
% 
