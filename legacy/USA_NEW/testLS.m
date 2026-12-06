%% Coefficients of Restitutuion
% <https://en.wikipedia.org/wiki/Coefficient_of_restitution Coefficients> of 
% $<math xmlns="http://www.w3.org/1998/Math/MathML" display="inline"><mrow><msub><mrow><mi 
% mathvariant="italic">C</mi></mrow><mrow><mi mathvariant="italic">r</mi></mrow></msub><mo>=</mo><mfrac><mrow><mi 
% mathvariant="italic">u</mi></mrow><mrow><mi mathvariant="italic">b</mi></mrow></mfrac></mrow></math>$
%% Setup parameters

H_0 = 10; % meter
V_0 = 25; % m/s
G = -9.8; % m/S^2
CR =  .8;

dt = .01;
T = 0:dt:20; % seconds
H = zeros(1,length(T));
V = zeros(1,length(T));

H(1) = H_0;
V(1:end) = V_0;
%% Simulation


for i = 2:length(T)
    V(i) = V(i-1) + G*dt;
    H(i) = H(i-1) + V(i)*dt;
    
    % bounce
    if (H(i) <= 0)
        V(i) = -V(i)*CR;
        H(i) = 0;
    end
    
end
%% Plotting


plot(T, H)
title('A')
plot(T, V)
title('Velocity')