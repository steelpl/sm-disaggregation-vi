function quantiles_all = to_get_quantiles_diff(input_datasets,coarse_or_not)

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

R = cell2mat(input_datasets(:,a)) - cell2mat(input_datasets(:,9));
quntile_1 = quantile(R,[0.5, 0.25, 0.75]); quntile_1 = round(quntile_1',4);
std_1 = round(nanstd(R),4);

RMSE = cell2mat(input_datasets(:,b)) - cell2mat(input_datasets(:,11));
quntile_2 = quantile(RMSE,[0.5, 0.25, 0.75]); quntile_2 = round(quntile_2',4);
std_2 = round(nanstd(RMSE),4);

Bias = cell2mat(input_datasets(:,c)) - cell2mat(input_datasets(:,13));
quntile_3 = quantile(Bias,[0.5, 0.25, 0.75]); quntile_3 = round(quntile_3',4);
std_3 = round(nanstd(Bias),4);

ubRMSE = cell2mat(input_datasets(:,d)) - cell2mat(input_datasets(:,15));
quntile_4 = quantile(ubRMSE,[0.5, 0.25, 0.75]); quntile_4 = round(quntile_4',4);
std_4 = round(nanstd(ubRMSE),4);

quantiles_all = [[quntile_1(1,1);std_1;quntile_1(2:3,1)],...
    [quntile_2(1,1);std_2;quntile_2(2:3,1)],...
    [quntile_3(1,1);std_3;quntile_3(2:3,1)],...
    [quntile_4(1,1);std_4;quntile_4(2:3,1)]];

end

