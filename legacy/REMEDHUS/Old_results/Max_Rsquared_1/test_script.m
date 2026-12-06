clear; close all; clc

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'

load(['Results_REMEDHUS_',RES,'.mat'])

if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

coeff_all = [];
for i = 1:size(Dataset_all,1)    
    
    mean_insituSM = nanmean(Dataset_all{i, 24}(:,2));
    std_insituSM = nanstd(Dataset_all{i, 24}(:,2));
    CV_insituSM = std_insituSM/mean_insituSM;   
    
    coeff_all = [coeff_all;mean_insituSM];

end
grades_coeff = min(coeff_all):0.02:max(coeff_all);
colorPoint = cbrewer('seq', 'Greens', size(grades_coeff,2));

% fullPath = ['SM_',RES,'_daily_ORI.mat'];
% fullPath =  ['SM_',RES,'_daily_GNE.mat'];
fullPath = ['SM_',RES,'_daily_GBI.mat']; 
% fullPath = ['SM_',RES,'_daily_BOX.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

meanFineSM = nanmean(sm_fine,3);
stdFineSM = nanstd(sm_fine,[],3);
CVFineSM = stdFineSM./meanFineSM;
mapData = meanFineSM;

a = 41.00; b = 41.75;
c = -5.75; d = -5.00;

% row_start = (90-b)/cellSizeTobe; row_end = (90-a)/cellSizeTobe-1;
% col_start = (180+c)/cellSizeTobe+1; col_end = (180+d)/cellSizeTobe;
% 
% mapData = single(NaN(180/cellSizeTobe,360/cellSizeTobe));
% mapData(row_start:row_end,col_start:col_end) = meanFineSM;

lat = a:cellSizeTobe:b;
lon = c:cellSizeTobe:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-cellSizeTobe b+cellSizeTobe]; lonlim = [c-cellSizeTobe d+cellSizeTobe]; 

% coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:0.25:d,...
    'PLineLocation',a:0.25:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:0.25:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:0.25:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight
axis square

colorBack = cbrewer('div','RdYlBu',40);
colormap(colorBack)
% caxis([0.18 0.30])
cbar = colorbar;%('Ticks',0.18:0.02:0.30);
% ylabel(cbar,'CV of SM')
ylabel(cbar,['Mean SM (','m^{3}','/','m^{3}',')'])

msize = 5; lw = 1;
for i = 1:size(Dataset_all,1)            
    % To determine grades
    temp_abs = abs(coeff_all(i,1) - grades_coeff);
    [~, colorIdx] = min(temp_abs); %index of closest value    
    
    h = plotm(double(Dataset_all{i,4}), double(Dataset_all{i,5}),...
        'ko','MarkerSize', msize,'LineWidth',lw);
    
    set(h,'MarkerEdgeColor','k',...
        'MarkerFaceColor',colorPoint(colorIdx,:))

end
hold off

set(gca,'fontsize',20);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',15);

saveas(gcf,['Results_figures/',RES,'_StationLocation_SM_MEAN_FINE'],'tif');    