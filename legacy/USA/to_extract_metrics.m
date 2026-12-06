function metrics_all = to_extract_metrics(input_datasets,coarse_or_not)

if coarse_or_not == 1
    a = 9;
    b = 11;
    c = 13;
    d = 15;
    
elseif coarse_or_not == 0
    a = 10;
    b = 12;
    c = 14;
    d = 16;
end

R = cell2mat(input_datasets(:,a));
RMSE = cell2mat(input_datasets(:,b));
Bias = cell2mat(input_datasets(:,c));
ubRMSE = cell2mat(input_datasets(:,d));

metrics_all = [R,RMSE,Bias,ubRMSE];

end

