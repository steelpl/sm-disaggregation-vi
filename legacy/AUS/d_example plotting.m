load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);


maxR = max(R_smooth, [],3);
maxR(tc >10 | wf >10) = NaN;
figure; imagesc(maxR)

K(tc >10 | wf >10) = NaN;
figure; imagesc(K)


Row = 29; Col = 197;
test = R_smooth(Row, Col, :); test = test(:); 
plot(test); 

Row = 29; Col = 197;
test = LPRM_od6(Row, Col, :); test = test(:); 
plot(test); 

% tempLst = ERA_st(Row, Col, :); tempLst = tempLst(:);
% figure; plot(tempLst);