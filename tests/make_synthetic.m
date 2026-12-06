function D = make_synthetic(n, seed)
%MAKE_SYNTHETIC Synthetic coarse/fine SM-VI data for one coarse cell (tests only).
rng(seed, 'twister');
T = 1095;                                  % 2009-2011, daily
t = (1:T).';
season = sin(2*pi*(t - 80)/365.25);

viC = 0.45 + 0.20*season + 0.02*randn(T, 1);
smC = 0.22 - 0.06*season + 0.03*randn(T, 1);
rain = rand(T, 1) < 0.08;                  % wetting events
smC = smC + filter(1, [1 -0.85], 0.05*rain);
smC = min(max(smC, 0.02), 0.45);
smC(rand(T, 1) < 0.25) = NaN;              % orbit/retrieval gaps
smC(500:530) = NaN;                        % a long gap
smC = single(smC);
viC = single(viC);

pattern = 0.15*peaks(n)/max(abs(peaks(n)), [], 'all');
viF = viC(:).' + pattern(:) + 0.03*randn(n*n, T);
viF = single(reshape(viF, n, n, T));
viF(1, end, :) = NaN;                      % a permanently missing pixel
viF(randi(n*n*T, round(0.01*n*n*T), 1)) = NaN;

D.smC = smC;
D.viC = viC;
D.viF = viF;
D.thetaS = single(0.42 + 0.05*rand(n));
D.i0 = 366;
D.i1 = 1095;
end
