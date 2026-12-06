


clear; close all; clc


load('NDVI_coarse.mat')

coord = NaN*ones(101,233,2);
for row = 1:101
    for col = 1:233
        coord(row,col,1) = col;
        coord(row,col,2) = 233 - row+1;
    end
end

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);
coastIdx = coastIdx(:); tobeRemoved = find(coastIdx ~= 1);

Coord = reshape(coord, [],2); 
Coord(tobeRemoved,:) = []; Coord = single(Coord);
for dateIdx = 2 %1:80
    
        vi = NDVI(:,:,dateIdx); vi = vi(:); vi(tobeRemoved,:) = [];
        tempDataset = [Coord, vi];
        [any_nan_rows, ~] = find(isnan(tempDataset));
        tempDataset(any_nan_rows,:) = []; tempDataset = double(tempDataset); % should be double
        
        S = variogram(tempDataset(:,1:2),tempDataset(:,3),'plotit',true);
    
end
