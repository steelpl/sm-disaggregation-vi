
alpha = []; Rsquared = [];
clay = []; sand = []; silt = [];
temperature = [];
for i = 1:size(Dataset_all,1)
    
    alpha = [alpha;Dataset_all{i, 29}];
    Rsquared = [Rsquared;Dataset_all{i, 21}];
    
    clay = [clay;Dataset_all{i, 30}];
    sand = [sand;Dataset_all{i, 31}];
    silt = [silt;Dataset_all{i, 32}];
    
    temperature = [temperature;Dataset_all{i, 17}];
    
end

[R_alpha,~] = corrcoef(Rsquared, alpha, 'rows', 'pairwise'); R_alpha = R_alpha(2,1);

[R_clay,~] = corrcoef(alpha, clay, 'rows', 'pairwise'); R_clay = R_clay(2,1);
[R_sand,~] = corrcoef(alpha, sand, 'rows', 'pairwise'); R_sand = R_sand(2,1);
[R_silt,~] = corrcoef(alpha, silt, 'rows', 'pairwise'); R_silt = R_silt(2,1);

[R_temp,~] = corrcoef(alpha, temperature, 'rows', 'pairwise'); R_temp = R_temp(2,1);