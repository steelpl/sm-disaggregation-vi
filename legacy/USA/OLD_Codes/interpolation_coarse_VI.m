% Scriped by : Seokhyeon Kim
% Date : 17-05-2016
% Matlab version : R2016a
% Objectives : Linearly interpolating 16-day VI to daily time step

clear; close all; clc;

load('dateNumSM.mat')
load('dateNumVI.mat')

load('EVI_coarse.mat')
load('NDVI_coarse.mat')

x = dateNumsVI; xq = dateNumsSM;

evi = single(NaN*ones(101,233,1248));
ndvi = single(NaN*ones(101,233,1248));
for row  = 1:101
    tic
    disp(num2str(row));
    for col = 1:233
        % EVI
        v = EVI(row, col,:); v = v(:);        
        evi(row, col,:) = interp1(x,v,xq);
        
        % NDVI
        v = NDVI(row, col,:); v = v(:);        
        ndvi(row, col,:) = interp1(x,v,xq);        
    end
    toc
end

saveFileName = 'EVI_COA_daily.mat';
save(saveFileName,'evi','-v7.3');

saveFileName = 'NDVI_COA_daily.mat';
save(saveFileName,'ndvi','-v7.3');