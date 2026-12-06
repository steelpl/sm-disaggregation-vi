% Scriped by : Seokhyeon Kim
% Date : 27-05-2016
% Matlab version : R2016a
% Objectives : VTCI development

clear; close all; clc

% MODIS VI
VI = 'EVI'; % 'NDVI' or 'EVI'

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);
[CC, ~] = geotiffread('wcs_25.tiff'); CC = double(CC(163:263,221:453));
CC(CC == 0) = NaN;

A = 1:3; % 1 : tropical
B = 4:7; % 2 : arid
C = 8:16; % 3 : temperate
D = 17:32; % 4 : cold & 5: polar
% D = 17:28; % 4 : cold
% E = 29:30;% 5 : polar

CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
% CC(ismember(CC, E)) = 105;

CC = CC - 100; CC(CC < 0) = NaN; CC_vector = CC(:);
no_CC  =unique(CC(:)); no_CC (isnan(no_CC) == 1) =[];

load('ERA_st.mat')
lst_all = ERA_st; lst_all = reshape(lst_all,[],1248);

load([VI, '_coarse_daily.mat'])
var_name = whos('-file',[VI,'_coarse_daily.mat']);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
vi_all = reshape(vi_coarse,[],1248);

deltaVI = 0.1;
for cc = 1:size(no_CC,1)
    ccIdx = find(cc == CC_vector);
    vi_temp = vi_all(ccIdx,:); vi_temp = vi_temp(:);
    lst_temp = lst_all(ccIdx,:); lst_temp = lst_temp(:);
    
    tempVT = [];
    for dvi = 0:deltaVI:1-deltaVI
        tempIdx = find(vi_temp >= dvi & vi_temp < (dvi+deltaVI));
        tempLst = lst_temp(tempIdx);
        
        if isempty(tempLst) == 1
            minLst = NaN; maxLst = NaN;
        else
            minLst = min(tempLst); maxLst = max(tempLst);
        end
        
        tempVT = [tempVT; dvi, dvi+deltaVI, minLst, maxLst];
        
    end
    
    vi = (tempVT(:,1)+tempVT(:,2))/2;
    minLST = tempVT(:,3); minLST = smooth(minLST,0.1,'rloess');
    maxLST = tempVT(:,4); maxLST = smooth(maxLST,0.1,'rloess');
    
    VT = [vi,minLST,maxLST];
    
    save_filename = ['VmaxTminT_',VI,'_CC_',num2str(cc),'.mat'];
    save(save_filename,'VT','-v7.3');
    
end

load(['VmaxTminT_',VI,'_CC_1.mat']); VT1 = VT;
load(['VmaxTminT_',VI,'_CC_2.mat']); VT2 = VT;
load(['VmaxTminT_',VI,'_CC_3.mat']); VT3 = VT;
load(['VmaxTminT_',VI,'_CC_4.mat']); VT4 = VT;

vtci = single(NaN*ones(101,233,1248));
for dateIdx = 1:size(vi_coarse,3)
    tic
    disp([num2str(dateIdx),' / ', num2str(size(vi_coarse,3))]);
    for row  = 1:101
        for col = 1:233
            
            CC_pt = CC(row,col);            
            tempVi = vi_coarse(row,col,dateIdx);
            tempLst = ERA_st(row,col,dateIdx);
            
            if coastIdx(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                    isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1 &&  isnan(CC_pt) ~= 1
                
                eval(['VT =','[','VT', num2str(CC_pt),'];']);
                
                vi = VT(:,1); minLST = VT(:,2); maxLST = VT(:,3);                
                minTemp = interp1(vi,minLST,tempVi);
                maxTemp = interp1(vi,maxLST,tempVi);
                
                vtci(row,col,dateIdx) = (maxTemp - tempLst)/(maxTemp-minTemp);
                
            end
        end
    end
    toc
end
 
 save_filename = ['VTCI_',VI,'_CC.mat'];
 save(save_filename,'vtci','-v7.3');