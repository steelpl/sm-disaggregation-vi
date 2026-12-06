function [R,RMSE,Bias,ubRMSE] = to_combine_eachMetric(a,b,c,d,e,f,g,h)

size_max = max([size(a,1), size(b,1),size(c,1),size(d,1),size(e,1),size(f,1),size(g,1),size(h,1)]);

R = NaN*ones(size_max,8);
R(1:size(a,1),1) = a(:,1);
R(1:size(b,1),2) = b(:,1);
R(1:size(c,1),3) = c(:,1);
R(1:size(d,1),4) = d(:,1);
R(1:size(e,1),5) = e(:,1);
R(1:size(f,1),6) = f(:,1);
R(1:size(g,1),7) = g(:,1);
R(1:size(h,1),8) = h(:,1);

RMSE = NaN*ones(size_max,8);
RMSE(1:size(a,1),1) = a(:,2);
RMSE(1:size(b,1),2) = b(:,2);
RMSE(1:size(c,1),3) = c(:,2);
RMSE(1:size(d,1),4) = d(:,2);
RMSE(1:size(e,1),5) = e(:,2);
RMSE(1:size(f,1),6) = f(:,2);
RMSE(1:size(g,1),7) = g(:,2);
RMSE(1:size(h,1),8) = h(:,2);

Bias = NaN*ones(size_max,8);
Bias(1:size(a,1),1) = a(:,3);
Bias(1:size(b,1),2) = b(:,3);
Bias(1:size(c,1),3) = c(:,3);
Bias(1:size(d,1),4) = d(:,3);
Bias(1:size(e,1),5) = e(:,3);
Bias(1:size(f,1),6) = f(:,3);
Bias(1:size(g,1),7) = g(:,3);
Bias(1:size(h,1),8) = h(:,3);

ubRMSE = NaN*ones(size_max,8);
ubRMSE(1:size(a,1),1) = a(:,4);
ubRMSE(1:size(b,1),2) = b(:,4);
ubRMSE(1:size(c,1),3) = c(:,4);
ubRMSE(1:size(d,1),4) = d(:,4);
ubRMSE(1:size(e,1),5) = e(:,4);
ubRMSE(1:size(f,1),6) = f(:,4);
ubRMSE(1:size(g,1),7) = g(:,4);
ubRMSE(1:size(h,1),8) = h(:,4);

end

