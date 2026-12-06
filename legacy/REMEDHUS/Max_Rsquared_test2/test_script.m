

C = VAR.SOIL(1,2); C = C/100;
OC = VAR.SOIL(2,2); %OC = OC/100;
S = VAR.SOIL(3,2); S = S/100;

OM = OC./0.58;

theta_33 = -0.251.*S + 0.195.*C + 0.011.*OM...
    + 0.006.*(S.*OM) - 0.027.*(C.*OM)...
    + 0.452.*(S.*C) + 0.299;
theta_33 = theta_33 + (1.283.*(theta_33.*theta_33)-0.374.*theta_33-0.015);

theta_S33 = 0.278.*S + 0.034.*C + 0.022.*OM ...
    - 0.018.*(S.*OM) - 0.027.*(C.*OM)...
    - 0.584.*(S.*C) + 0.078;
theta_S33 = theta_S33 + (0.636.*theta_S33 - 0.107);

theta_s = theta_33 + theta_S33 - 0.097*S + 0.043

THETA_S = VAR.SOIL(4,2)