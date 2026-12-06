close all; clear all; clc

date_list = FUN_GenDateList(2009, 2011);
startDate = 20100101; startInd = find(startDate == date_list(:,1)); % Start date of timeseries
endDate = 20111231; endInd = find(endDate == date_list(:,1)); % End date of timeseries
date_list_selected = date_list(startInd:endInd,:);

clear; close all; clc;

RES = 'MED'; % Spatial resolution 'MED' or 'FINE'
CNT = [];% '_USA'; % '_CONST', '_USA', or []

TYP = 'ORI'; % 'ORI', 'GNE', 'GBI', 'BOX', 'TEST', 'JFL'

 load(['Results_REMEDHUS_',RES,'.mat'])

fullPath = ['SM_',RES,'_daily_',TYP,'.mat'];
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['sm_fine = ',var_name,';']); eval(['clear ',var_name,';']);

cellSizeCoarse = 0.25; % in degree    
if strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

a = 41.00; b = 41.75; % Latitude limits
c = -5.75; d = -5.00; % Longitude limits

mapData = sm_fine(:,:,142); % 2010.5.22

lat = a:cellSizeCoarse:b;
lon = c:cellSizeCoarse:d;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    
    
axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',c:cellSizeCoarse:d,...
    'PLineLocation',a:cellSizeCoarse:b,...    
    'MLabelParallel','north',...    
    'Grid','on')

hold on

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,mapData);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',c:cellSizeCoarse:d,'FontSize',8,'MLabelRound',-2)
plabel('PLabelLocation',a:cellSizeCoarse:b,'FontSize',8,'PLabelRound',-2)
axis off
axis tight

colorScheme = cbrewer('div','RdYlBu',1000);
colorScheme(1,:) = [1 1 1];
colormap(colorScheme)
caxis([0 0.60])
cbar = colorbar;%('Ticks',0.20:0.1:0.60,'location','eastoutside');
% ylabel(cbar,'CV of NDVI')
ylabel(cbar,['Soil moisture (','m^{3}','/','m^{3}',')'])

msize = 10; lw = 2;
for i = 1:size(Dataset_all,1)    
    plotm(double(Dataset_all{i, 4}),  double(Dataset_all{i, 5}),...
        'k+','MarkerSize', msize,'LineWidth',lw);       

end

hold off

axis square

set(gca,'fontsize',16);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',16);



