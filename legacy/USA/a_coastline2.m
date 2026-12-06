% Scriped by : Seokhyeon Kim
% Date : 16-03-2014
% Matlab version : R2012b
% Object : To make waterside map

clear all; close all; clc
load('land_water_mask_qd.mat');
land_sea_map = landwatermaskqd; % sea = 0, land = 1

coastline_map = land_sea_map;
land_sea_map = repmat(land_sea_map,3);
for row=721:1440
    for col=1441:2880        
        
        neighbours = land_sea_map(row-2:row+2, col-2:col+2); 
        neighbours = neighbours(:); neighbours(13) = [];
        if sum(neighbours) < 24            
            coastline_idx = 1;
        end
        
        if land_sea_map(row,col)~=0 && coastline_idx == 1;
            coastline_map(row-720, col-1440) = 2;
            % 0 = water, 1 = land, 2 = waterside
        end
        
        coastline_idx = 0;
        
    end
end

% 0 = water, 1 = land, 2 = waterside

save_filename = 'coastline_map2.mat';
save(save_filename,'coastline_map','-v7.3');
 
figure('units','normalized','outerposition',[0 0 1 1]);
imagesc(coastline_map);
% colormap (cm);
contourcmap('jet',[0:0.5:2],'colorbar','on','location','horizontal');
