function [vi, minLST, maxLST] = fun_vi_MaxMin_LST(row,col,no_neigh, vi_coarse,lst_all,allTemp)

row_start = row - no_neigh; row_start(row_start<1) = 1;
row_end = row + no_neigh; row_end(row_end>101) = 101;

col_start = col - no_neigh; col_start(col_start<1) = 1;
col_end = col + no_neigh; col_end(col_end>233) = 233;

vi_temp = vi_coarse(row_start:row_end,col_start:col_end,:); vi_temp = vi_temp(:);
lst_temp = lst_all(row_start:row_end,col_start:col_end,:); lst_temp = lst_temp(:);

if allTemp == 0
    lst_temp(lst_temp<273.15) = NaN;
    vi_temp(lst_temp<273.15) = NaN;
end

[lst_temp,~,~] = deleteoutliers(lst_temp,0.05,1);
[vi_temp,~,~] = deleteoutliers(vi_temp,0.05,1);


% Linear regression for U/L boundary
tempVT = [];
%             minvi = min(vi_temp); maxvi = max(vi_temp); deltaVI = (maxvi - minvi)/10;
deltaVI = 0.01;
for dvi = 0.15:deltaVI:0.85
    tempIdx = find(vi_temp >= dvi & vi_temp < (dvi+deltaVI));
    tempLst = lst_temp(tempIdx);
    
    if isempty(tempLst) == 1
        minLst = NaN; maxLst = NaN;
        
    else
        minLst = min(tempLst); maxLst = max(tempLst);
        
    end
    
    tempVT = [tempVT; dvi, dvi+deltaVI, minLst, maxLst];
    
end

[any_nan_rows, ~] = find(isnan(tempVT));
tempVT(any_nan_rows,:) = [];

vi = (tempVT(:,1)+tempVT(:,2))/2;
minLST = tempVT(:,3); %minLST = smooth(minLST,0.1,'rlowess');
maxLST = tempVT(:,4); %maxLST = smooth(maxLST,0.1,'rlowess');

%             [minLST,~,~] = deleteoutliers(minLST,0.05,1);
%             [maxLST,~,~] = deleteoutliers(maxLST,0.05,1);

end

