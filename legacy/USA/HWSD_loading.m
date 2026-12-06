
% clear; close all; clc;
% 
% load('HWSD.mat')
% load('HWSD_DB.mat')
% 
% clay = single(NaN*ones(size(HWSD)));
% sand = single(NaN*ones(size(HWSD)));
% silt = single(NaN*ones(size(HWSD)));
% USDA = single(NaN*ones(size(HWSD)));

for row = 1:size(HWSD,1)
    tic
    for col = 1:size(HWSD,2)
        
        if HWSD(row,col) ~= 0
            theIdx = find(HWSD(row,col) == database(:,1));
            
            clay(row,col) = database(theIdx,2);
            sand(row,col) = database(theIdx,3);
            silt(row,col) = database(theIdx,4);
            USDA(row,col) = database(theIdx,5);
            
        end
        
    end
    toc
end

save_filename = 'HWSD_clay.mat';
save(save_filename,'clay','-v7.3');

save_filename = 'HWSD_sand.mat';
save(save_filename,'sand','-v7.3');

save_filename = 'HWSD_silt.mat';
save(save_filename,'silt','-v7.3');

save_filename = 'HWSD_USDA.mat';
save(save_filename,'USDA','-v7.3');


% Initial setting
cellSizeOriginal = 0.00833333333333 ; % in degree
cellSizeMED = 0.01; % in degree
cellSizeCOA = 0.25; % in degree

cellSizeRatio_MED =cellSizeOriginal/cellSizeMED;
cellSizeRatio_COA =cellSizeOriginal/cellSizeCOA;

clay_MED = imresize(clay,cellSizeRatio_MED,'nearest');
clay_COA = imresize(clay,cellSizeRatio_COA,'nearest');

sand_MED = imresize(sand,cellSizeRatio_MED,'nearest');
sand_COA = imresize(sand,cellSizeRatio_COA,'nearest');

silt_MED = imresize(silt,cellSizeRatio_MED,'nearest');
silt_COA = imresize(silt,cellSizeRatio_COA,'nearest');

warning('off','all')
USDA_COA = single(NaN*ones(size(clay_COA)));
for row = 1:720
    tic
    for col = 1:1440
        temp_sand = sand_COA(row,col); temp_sand = temp_sand/100;
        temp_clay = clay_COA(row,col); temp_clay = temp_clay/100;
        
        if isnan(temp_sand) ~= 1 && isnan(temp_clay) ~= 1
            [~, ~, SCINT] = soil_classification(temp_sand, temp_clay, 'usda',0);
            USDA_COA(row,col) = SCINT;
            
        end
    end
    toc
end


save_filename = 'HWSD_clay_MED.mat';
save(save_filename,'clay_MED','-v7.3');

save_filename = 'HWSD_clay_COA.mat';
save(save_filename,'clay_COA','-v7.3');

save_filename = 'HWSD_sand_MED.mat';
save(save_filename,'sand_MED','-v7.3');

save_filename = 'HWSD_sand_COA.mat';
save(save_filename,'sand_COA','-v7.3');

save_filename = 'HWSD_silt_MED.mat';
save(save_filename,'silt_MED','-v7.3');

save_filename = 'HWSD_silt_COA.mat';
save(save_filename,'silt_COA','-v7.3');

save_filename = 'HWSD_USDA_COA.mat';
save(save_filename,'USDA_COA','-v7.3');


            
        
       