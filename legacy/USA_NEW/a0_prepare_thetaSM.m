% Scriped by : Seokhyeon Kim
% Date : 30-09-2016
% Matlab version : R2016a
% Objectives : to prepare theth_s


clear; close all; clc;

load('THETA_S.mat')

RES = 'MED'; % Spatial resolution'COA' , 'MED' or 'FINE'

if strcmp(RES,'COA') == 1        
    cellSizeTobe = 0.25; % in degree
    
elseif strcmp(RES,'MED') == 1        
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1    
    cellSizeTobe = 0.01; % in degree
    
end

a = 24.25; b = 49.50; % Latitude boundary
c = -125.00; d = -66.75; % Longitude boundary

ROW_start = (90-b)/cellSizeTobe+1; ROW_end = (90-a)/cellSizeTobe;
COL_start = (180+c)/cellSizeTobe+1; COL_end = (180+d)/cellSizeTobe;

maxSM_all = imresize(theta_s, 0.05/cellSizeTobe);
maxSM_all = maxSM_all(ROW_start:ROW_end,COL_start:COL_end);

save_filename = ['THETA_S_',RES,'.mat'];
save(save_filename,'maxSM_all','-v7.3');

