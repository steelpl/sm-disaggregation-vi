function metrics_all = to_extract_metrics_delta(input_datasets,coarse_or_not)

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

R = cell2mat(input_datasets(:,a))-cell2mat(input_datasets(:,9));
RMSE = cell2mat(input_datasets(:,b))-cell2mat(input_datasets(:,11));
Bias = cell2mat(input_datasets(:,c))-cell2mat(input_datasets(:,13));
ubRMSE = cell2mat(input_datasets(:,d))-cell2mat(input_datasets(:,15));

metrics_all = [R,RMSE,Bias,ubRMSE];

end

