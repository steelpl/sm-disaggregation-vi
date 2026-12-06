% Scriped by : Seokhyeon Kim
% Date : 27-05-2016
% Matlab version : R2016a
% Objectives : VTCI development

clear; close all; clc

% MODIS VI
VI = 'NDVI'; % 'NDVI' or 'EVI'

load('coastline_map.mat'); coastIdx = coastline_map(163:263,221:453);
load('ERA_st.mat')
lst_all = ERA_st; lst_all = lst_all(:);

load([VI, '_coarse_daily.mat'])
var_name = whos('-file',[VI,'_coarse_daily.mat']);
var_name = var_name.name; eval(['vi_coarse = ',var_name,';']); eval(['clear ',var_name,';']);
vi_all = vi_coarse(:);

deltaVI = 0.01;

tempVT = [];
for dvi = 0:deltaVI:1-deltaVI
    tempIdx = find(vi_all >= dvi & vi_all < (dvi+deltaVI));
    tempLst = lst_all(tempIdx);
    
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

 save_filename = ['VmaxTminT_',VI,'.mat'];
 save(save_filename,'VT','-v7.3'); 
 
 load(['VmaxTminT_',VI,'.mat']); 
 vtci = single(NaN*ones(101,233,1248));
 for dateIdx = 1:size(vi_coarse,3)
     tic
     disp([num2str(dateIdx),' / ', num2str(size(vi_coarse,3))]);
     for row  = 1:101
         for col = 1:233
             tempVi = vi_coarse(row,col,dateIdx);
             tempLst = ERA_st(row,col,dateIdx);
             
             if coastIdx(row, col) == 1 &&... % 0: water, 1: in-land, 2: waterside
                     isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                 
                 vi = VT(:,1); minLST = VT(:,2); maxLST = VT(:,3);                 
                 minTemp = interp1(vi,minLST,tempVi);
                 maxTemp = interp1(vi,maxLST,tempVi);
                                  
                 vtci(row,col,dateIdx) = (maxTemp - tempLst)/(maxTemp-minTemp);
                
             end
         end
     end
     toc
 end
 
 save_filename = ['VTCI_',VI,'.mat'];
 save(save_filename,'vtci','-v7.3');