function [ output_args ] = toplot_globalmap(map_data)

lat=[-89.875:0.25:90];
lon=[-179.875:0.25:180];
[lon lat]=meshgrid(lon,lat);
lat=flipud(lat);
% latlim=[-60 75]; lonlim=[-180 180]; % you can change this latlim and lonlim to define the window you want to show
latlim=[24.25 49.5]; lonlim=[-125 -66.75]; % you can change this latlim and lonlim to define the window you want to show
coast=load('coast');
load worldlo

figure('units','normalized','outerposition',[0 0 1 1]);

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',60,...
    'PLineLocation',30,...
    'MLabelParallel','south')

h = displaym(POline);
set(h,'color','k')

pcolorm(lat,lon,map_data);
framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',60,'FontSize',8)
plabel('PLabelLocation',30,'FontSize',8)
axis off
axis tight

end