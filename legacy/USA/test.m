
for i = 1:1248
    
    imagesc(lst_linear_filled(:,:,i));
    
end


close all

startDate_pro_idx = find(20150101 == date_list_selected(:,1));
endDate_pro_idx = find(20151231 == date_list_selected(:,1));

Date_partial = Date(startDate_pro_idx:endDate_pro_idx,1);
p_stn_partial = p_stn(startDate_pro_idx:endDate_pro_idx,1);
insitu_sm_1_partial = insitu_sm_1(startDate_pro_idx:endDate_pro_idx,1);
insitu_sm_2_partial = insitu_sm_2(startDate_pro_idx:endDate_pro_idx,1);
coarse_sm_partial = coarse_sm(startDate_pro_idx:endDate_pro_idx,1);
fine_sm_1_partial = fine_sm_1(startDate_pro_idx:endDate_pro_idx,1);
fine_sm_2_partial = fine_sm_2(startDate_pro_idx:endDate_pro_idx,1);


figure('units','normalized','outerposition',[0 0 1 1]);

subplot(4,1,1);
p = bar(Date_partial,p_stn_partial,0.1,'b');
axis tight
h1 = gca;
set(h1,'YLim',[0 100],'YTick',0:50:100,...
    'XTick',[],'XTickLabel',[],'Ydir','reverse')
ylabel(h1,'P (mm)');

subplot(4,1,3:4);
% idx = ~isnan(fine_sm_1);
% p1 = plot(Date(idx),coarse_sm(idx),'k-','Linewidth',0.1);
p1 = scatter(Date_partial,coarse_sm_partial,a,ones(size(coarse_sm_partial)),'filles','o',...
    'MarkerEdgeColor',[150/255, 150/255, 150/255],...
    'MarkerFaceColor',[150/255, 150/255, 150/255]); % plot(Date,coarse_sm,'b+','Linewidth',0.1);
hold on

idx = ~isnan(fine_sm_1_partial);
p2 = plot(Date_partial(idx),fine_sm_1_partial(idx),'r-','Linewidth',0.1);
% p21 = scatter(Date,fine_sm_1,a,c,'filles','d',...
%     'MarkerEdgeColor','r',...
%     'MarkerFaceColor','r'); %plot(Date,fine_sm,'r*','Linewidth',0.1);

idx = ~isnan(fine_sm_2_partial);
p3 = plot(Date_partial(idx),fine_sm_2_partial(idx),'b-','Linewidth',0.1);
% p31 = scatter(Date,fine_sm_2,a,c,'filles','d',...
%     'MarkerEdgeColor','b',...
%     'MarkerFaceColor','b'); %plot(Date,fine_sm,'r*','Linewidth',0.1);

hold off

%         subplot(4,1,3:4);
%         p1 = plot(Date(~isnan(coarse_sm)),coarse_sm(~isnan(coarse_sm)),'b--','Linewidth',0.1);
%         hold on
%         p2 = plot(Date(~isnan(fine_sm)),fine_sm(~isnan(fine_sm)),'r-','Linewidth',0.5);
%         hold off

hleg2 = legend([p1,p2,p3],...
    'Coarse SM',...%'Coarse SM',...
    stn_name_1,...%'Fine SM',...
    stn_name_2,...%'Fine SM',...
    'Location','northeast',...
    'Orientation','horizontal');

set(hleg2,'Interpreter','none')
% axis tight
% Dates = [20131101;20131201;20140101;20140201;20140228];
% xData = [];
% for i = 1:size(Dates,1)
%     xData = [xData;datenum(num2str(Dates(i,1)),'yyyymmdd')];
% end
xData = linspace(Date_partial(1,1), Date_partial(end,1),5);

xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'dd-mmm-yyyy'));
h = gca;
set(h,'xLim',[Date_partial(1,1) Date_partial(end,1)])

ylabel(['Soil Moisture (','m^3','/','m^3',')']);

set(h,'YLim',[-0.1 1.4],'YColor', 'k','YTick',0:0.2:1)
set(findall(gcf,'-property','FontSize'),'FontSize',15)


% load('Results_MED_LPRM_NDVI_MEM_const10_1.mat')
% load('TRMM.mat')
% precip = p;
% 
% var_sorting = [];
% for i =1:size(Dataset_all,1)
%     
%     no_data = Dataset_all{i, 8};
%     temp_fineSM = Dataset_all{i, 28};
%     temp_fineSM = nanmean(temp_fineSM,3);
%     
%     std_fineSM = nanstd(temp_fineSM(:));
%     
%     var_sorting = [var_sorting;i,no_data,std_fineSM];
%     
% end
% 
% no_data = var_sorting(:,2);
% var_sorting((no_data<100),:) = [];
% 
% var_sorting = sortrows(var_sorting,-3);
% 
% stnIdx_high = var_sorting(1:4,1); % high variability
% stnIdx_low = var_sorting(end-3:end,1); stnIdx_low = flipud(stnIdx_low);% low variability
% 
% stnIdx_toPlot = [162;163];
% % stnIdx_toPlot = stnIdx_high;
% 
% date_list = FUN_GenDateList(2010, 2020);
% startDate = 20120801; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
% endDate = 20151231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
% date_list_selected = date_list(startInd:endInd,:);
% 
% % Start and end date of satellite data and generate datenumber
% startDate_pro_idx = find(20130101 == date_list_selected(:,1));
% endDate_pro_idx = find(20151231 == date_list_selected(:,1));
% 
% a = 10;
% mean_insituSM = [];
% for i = 1:size(stnIdx_toPlot,1)
%     
%     stn_name = Dataset_all{stnIdx_toPlot(i,1), 3};
%     
%     Row_stn = Dataset_all{stnIdx_toPlot(i,1), 1};
%     Col_stn = Dataset_all{stnIdx_toPlot(i,1), 2};
%     
%     p_stn = precip(Row_stn,Col_stn,:); p_stn = p_stn(:);
%     p_stn(1:startDate_pro_idx-1) = [];
%     
%     allData = Dataset_all{stnIdx_toPlot(i,1), 25};
%     Date = allData(:,1);
%     
%     insitu_sm = allData(:,2);
%     mean_insitu = nanmean(insitu_sm);
%     std_insitu = nanstd(insitu_sm);
%     
%     mean_insituSM = [mean_insituSM; nanmean(insitu_sm)];
%     
%     coarse_sm = allData(:,3);
%     mean_coarse = nanmean(coarse_sm);
%     std_coarse = nanstd(coarse_sm);
%     coarse_sm = (coarse_sm - mean_coarse).*std_insitu/std_coarse + mean_insitu;
%     
%     corr_coarse = round(Dataset_all{stnIdx_toPlot(i,1), 9},2);
% %     idx=find(~isnan(coarse_sm));
% %     coarse_sm=interp1(Date(idx),coarse_sm(idx),Date,'linear');
%     
%     fine_sm = allData(:,4);
%     mean_fine = nanmean(fine_sm);
%     std_fine = nanstd(fine_sm);
%     fine_sm = (fine_sm - mean_fine).*std_insitu/std_fine + mean_insitu;
%     
%     corr_fine = round(Dataset_all{stnIdx_toPlot(i,1), 10},2);
% %     idx=find(~isnan(fine_sm));
% %     fine_sm=interp1(Date(idx),fine_sm(idx),Date,'linear');
%     
%     c = ones(size(fine_sm));
%     
%     figure('units','normalized','outerposition',[0 0 1 1]);
%     subplot(4,1,1);
%     p = bar(Date,p_stn,2,'b');
%     axis tight
%     h1 = gca;
%     set(h1,'YLim',[0 100],'YTick',0:50:100,...
%         'XTick',[],'XTickLabel',[],'Ydir','reverse')
%     ylabel(h1,'P (mm)');
%     
%     subplot(4,1,3:4);
%     p1 = scatter(Date,coarse_sm,a,c,'filles','o',...
%         'MarkerEdgeColor',[103/255, 169/255, 207/255],...
%         'MarkerFaceColor',[103/255, 169/255, 207/255]);    % plot(Date,coarse_sm,'b+','Linewidth',0.1);
%     hold on
%     p2 = scatter(Date,fine_sm,a,c,'filles','d',...
%         'MarkerEdgeColor',[239/255, 138/255, 98/255],...
%         'MarkerFaceColor',[239/255, 138/255, 98/255]); %plot(Date,fine_sm,'r*','Linewidth',0.1);
%     p3 = plot(Date,insitu_sm,'b-','Linewidth',1);
%     hold off
%     
%     %         subplot(4,1,3:4);
%     %         p1 = plot(Date(~isnan(coarse_sm)),coarse_sm(~isnan(coarse_sm)),'b--','Linewidth',0.1);
%     %         hold on
%     %         p2 = plot(Date(~isnan(fine_sm)),fine_sm(~isnan(fine_sm)),'r-','Linewidth',0.5);
%     %         hold off
%     
%     hleg2 = legend([p1,p2,p3],...
%         ['Coarse SM (R= ',num2str(corr_coarse),')'],...%'Coarse SM',...
%         ['Fine SM (R= ',num2str(corr_fine),')'],...%'Fine SM',...
%         ['In situ SM (',stn_name,')'],...
%         'Location','northeast',...
%         'Orientation','horizontal');
%     
%     set(hleg2,'Interpreter','none')
%     
% %     hleg1 = legend([p1,p2],...
% %         ['Coarse SM (R= ',num2str(corr_coarse),')'],...
% %         ['Fine SM (R= ',num2str(corr_fine),')'],...
% %         'Location','northoutside',...
% %         'Orientation','vertical');
%     
%     xData = linspace(Date(1,1), Date(end,1),9);
%     xData = double(xData);
%     set(gca,'XTick',xData);
%     set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));
%     axis tight
%     
%     ylabel(['Soil Moisture (','m^3','/','m^3',')']);
%     ylim([0 0.6])
%     
%     set(findall(gcf,'-property','FontSize'),'FontSize',15)
%     
%     saveas(gcf,['Results_figures/',stn_name],'fig');
%     saveas(gcf,['Results_figures/',stn_name],'tif');
%     
% %     close all
%     
% end
% 
% 
% 
% clear; clc
% 
% load('NDVI_MED_smoothn_daily\ROW_11_COL_32.mat')
% vtci_new = vi_fine_smoothn_daily;
% load('OLD_Results\NDVI_MED_smoothn_daily\ROW_11_COL_32.mat')
% vtci_old = vi_fine_smoothn_daily;
% 
% for dateIDX = 1:1248
% 
%     test_new = vtci_new(:,:,dateIDX);
%     noData_new = sum(~isnan(test_new(:)));
% 
%     test_old = vtci_old(:,:,dateIDX);
%     noData_old = sum(~isnan(test_old(:)));
% 
%     subplot(1,2,1);
%     imagesc(test_new)
%     colorbar
%     axis square
%     title(['NEW - ', num2str(noData_new)])
% 
%     subplot(1,2,2);
%     imagesc(test_old)
%     colorbar
%     axis square
%     title(['OLD - ', num2str(noData_old)])
% 
% 
% end


% load('NDVI_VTCI_GRID_MED_daily\ROW_5_COL_53.mat')
% revised = vtci;
% load('NDVI_VTCI_GRID_MED_daily - Copy\ROW_5_COL_53.mat')
% original  =vtci;
% 
% 
% for dateIDX = 1:1248
% 
%     test_revised = revised(:,:,dateIDX);
%     noData_revised = sum(~isnan(test_revised(:)));
%     
%     test_original = original(:,:,dateIDX);
%     noData_original = sum(~isnan(test_original(:)));
%         
%     subplot(1,2,1);
%     imagesc(test_revised)
%     colorbar       
%     title('revised')
%     
%     subplot(1,2,2);
%     imagesc(test_original)
%     colorbar       
%     title('original')
%    
% end
% noData = [];
% for dateIDX = 1:1248
% 
%     test_NDVI = vi_fine_daily(:,:,dateIDX);
%     noData_NDVI = sum(~isnan(test_NDVI(:)));
%     
%     test_LST = lst_smoothn(:,:,dateIDX);
%     noData_LST = sum(~isnan(test_LST(:)));
%     
%     test_vtci = vtci(:,:,dateIDX);
%     noData_vtci = sum(~isnan(test_vtci(:)));
%     
%     noData  = [noData;noData_NDVI,noData_LST,noData_vtci];
%     
% %     subplot(1,3,1);
% %     imagesc(test_NDVI)
% %     colorbar    
% %     axis square    
% %     title(['NDVI - ', num2str(noData_NDVI)])
% %     
% %     subplot(1,3,2);
% %     imagesc(test_LST)
% %     colorbar    
% %     axis square    
% %     title(['LST - ', num2str(noData_LST)])
% %     
% %     subplot(1,3,3);
% %     imagesc(test_vtci)
% %     colorbar    
% %     axis square    
% %     title(['VTCI - ', num2str(noData_vtci)])
% 
% end
% 
% for dateIDX = 1:1248
% 
%     test_myd11a1 = lst(:,:,dateIDX);
%     noData_myd11a1 = sum(~isnan(test_myd11a1(:)));
%     
%     test_neigh = lst_neigh_filled(:,:,dateIDX);
%     noData_neigh = sum(~isnan(test_neigh(:)));
%     
%     test_linear = lst_linear_filled(:,:,dateIDX);
%     noData_filled = sum(~isnan(test_linear(:)));
%     
%     test_smoothn = lst_smoothn(:,:,dateIDX);
%     noData_smoothn = sum(~isnan(test_smoothn(:)));
%     
% 
%     subplot(2,2,1);
%     imagesc(test_myd11a1)
%     colorbar
%     caxis([260, 310])
%     axis square
%     title(['MYD11A1 - ', num2str(noData_myd11a1)])
%     
%     subplot(2,2,2);
%     imagesc(test_neigh)
%     colorbar
%     caxis([260, 310])
%     axis square
%     title(['Neighbour - ', num2str(noData_neigh)])
% 
%     subplot(2,2,3);
%     imagesc(test_linear)
%     colorbar
%     caxis([260, 310])
%     axis square
%     title(['Neighbour + LPRM - ', num2str(noData_filled)])
%     
%     subplot(2,2,4);
%     imagesc(test_smoothn)
%     colorbar
%     caxis([260, 310])
%     axis square
%     title(['Neighbour + LPRM + smoothn - ', num2str(noData_smoothn)])
% 
% end
% 
% for dateIDX = 1:1248
% 
%     test_lst_combined = lst_combined(:,:,dateIDX); 
%     noData_neigh = sum(~isnan(test_lst_combined(:)));
%     test_lst_combined_new = lst_combined_new(:,:,dateIDX); 
%     noData_new = sum(~isnan(test_lst_combined_new(:)));
%         
%     subplot(2,1,1);
%     imagesc(test_lst_combined)
%     colorbar    
%     title(['Combined MODIS LST OLD - ',num2str(noData_neigh)])    
%     
%     subplot(2,1,2);
%     imagesc(test_lst_combined_new)
%     colorbar        
%     title(['Combined MODIS LST NEW - ',num2str(noData_new)])    
%     
%     
% end
% 
% for dateIDX = 1:1248
% 
%     test_lst_smoothn = lst_smoothn(:,:,dateIDX); 
%     test_lst_filled_linear = lst_filled_linear(:,:,dateIDX);
% 
%     subplot(1,2,1);
%     imagesc(test_lst_smoothn)
%     colorbar
%     axis square
%     title('Smoothn LST')
% 
%     subplot(1,2,2);
%     imagesc(test_lst_filled_linear)
%     colorbar
%     axis square
%     title('Linearly filled LST')    
%     
%     [R,~] = corrcoef(test_lst_smoothn(:), test_lst_filled_linear(:), 'rows', 'pairwise');
%     R = R(2,1)
% 
% end
% 
% 
% 
% for dateIDX = 1:1248
%     test_lst = lst_smoothn(:,:,dateIDX);
%     test_vi = vi_fine_filled_daily(:,:,dateIDX);
%     test_NDVI = vtci(:,:,dateIDX);    
%     test_sm = DataSet{1, 18}(:,:,dateIDX);  
%         
%     subplot(2,2,1);
%     imagesc(test_lst)
%     colorbar  
%     axis square
%     title('LST')
%     
%     subplot(2,2,2);
%     imagesc(test_vi)
%     colorbar    
%     axis square
%     title('NDVI')
%     
%     subplot(2,2,3);
%     imagesc(test_NDVI)
%     colorbar    
%     axis square
%     title('VTCI')   
%     
%     subplot(2,2,4);
%     imagesc(test_sm)
%     colorbar
%     axis square
%     title('SM')    
%     
% end
% 
% 
% % load('MODIS_lst_smoothn.mat')
% % load('NDVI_COA_smoothn_daily.mat')
% % load('VTCI_NDVI_GRID_COA.mat')
% % load('LPRM_raw.mat')
% % 
% % for dateIDX = 1:1248
% %     test_lst = lst_smoothn(:,:,dateIDX);
% %     test_vi = ndvi(:,:,dateIDX);
% %     test_vtci = vtci(:,:,dateIDX);
% %     test_sm = sm(:,:,dateIDX);
% %         
% %     subplot(2,2,1);
% %     imagesc(test_lst)
% %     colorbar    
% %     title('LST')
% %     
% %     subplot(2,2,2);
% %     imagesc(test_vi)
% %     colorbar    
% %     title('NDVI')
% %     
% %     subplot(2,2,3);
% %     imagesc(test_vtci)
% %     colorbar    
% %     title('VTCI')
% %     
% %     subplot(2,2,4);
% %     imagesc(test_sm)
% %     colorbar    
% %     title('SM')
% %     
% % end
% 
% 
% 
% 
% 
% for dateIDX = 1:1248
% 
%     test_raw = lst(:,:,dateIDX); % Aqua
%     test_neigh = lst_combined(:,:,dateIDX); % Aqua +Terra
%     test_filled = lst_filled(:,:,dateIDX);     
%     test_linear_filled = lst_linear_filled(:,:,dateIDX);     
% 
%     subplot(2,2,1);
%     imagesc(test_raw)
%     colorbar
%     axis square
%     title('Raw')
% 
%     subplot(2,2,2);
%     imagesc(test_neigh)
%     colorbar
%     axis square
%     title('Combined')
%     
%     subplot(2,2,3);
%     imagesc(test_filled)
%     colorbar
%     axis square
%     title('Filled')
%     
%     subplot(2,2,4);
%     imagesc(test_linear_filled)
%     colorbar
%     axis square
%     title('Linear Filled')
% 
% end
% 
% 
% % AQUA = single(AQUA); AQUA(AQUA==0)=NaN;AQUA=AQUA*0.1;
% % TERRA = single(TERRA); TERRA(TERRA==0)=NaN;TERRA=TERRA*0.1;
% % 
% % figure
% % 
% % subplot(2,1,1);
% % imagesc(AQUA)
% % colorbar
% % axis square
% % 
% % subplot(2,1,2);
% % imagesc(TERRA)
% % colorbar
% % axis square
% % 
% % AQUA_TODAY = single(AQUA_TODAY); 
% % AQUA_TODAY(AQUA_TODAY==0)=NaN;
% % AQUA_TODAY(AQUA_TODAY<7500 | AQUA_TODAY>65535) = NaN;
% % AQUA_TODAY=AQUA_TODAY*0.02;
% % 
% % AQUA_tomorrow = single(AQUA_tomorrow); 
% % AQUA_tomorrow(AQUA_tomorrow==0)=NaN;
% % AQUA_tomorrow(AQUA_tomorrow<7500 | AQUA_tomorrow>65535) = NaN;
% % AQUA_tomorrow=AQUA_tomorrow*0.02;
% % 
% % TERRA_TODAY = single(TERRA_TODAY); 
% % TERRA_TODAY(TERRA_TODAY==0)=NaN;
% % TERRA_TODAY(TERRA_TODAY<7500 | TERRA_TODAY>65535) = NaN;
% % TERRA_TODAY=TERRA_TODAY*0.02;
% % 
% % 
% % subplot(3,1,1);
% % imagesc(TERRA_TODAY)
% % colorbar
% % axis square
% % 
% % subplot(3,1,2);
% % imagesc(AQUA_TODAY)
% % colorbar
% % axis square
% % 
% % subplot(3,1,3);
% % imagesc(TERRA_TODAY-AQUA_TODAY)
% % colorbar
% % axis square
% % 
% % 
% % TERRA_TODAY-AQUA_TODAY
% 
% % for dateIDX = 1:1248    
% %     
% %     test_TERR = MOD(:,:,dateIDX);
% %     test_AQUA = MYD(:,:,dateIDX);
% %     test_Diff = test_TERR - test_AQUA;
% %     
% %     subplot(3,1,1);
% %     imagesc(test_TERR)
% %     colorbar
% %     axis square
% %     
% %     subplot(3,1,2);
% %     imagesc(test_AQUA)
% %     colorbar
% %     axis square
% %     
% %     subplot(3,1,3);
% %     imagesc(test_Diff)
% %     colorbar
% %     axis square
% %     
% % end
% 
% 
% 
% 
% 
% 
% 
