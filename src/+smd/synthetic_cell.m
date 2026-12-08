function D = synthetic_cell(n, seed)
%SYNTHETIC_CELL Synthetic coarse and fine SM/VI data for one coarse cell.
%   D = smd.synthetic_cell(n, seed) returns daily series for 2009-2011 (1095
%   days): coarse SM D.smC (about 25% random gaps plus a 31-day gap), coarse VI
%   D.viC, fine VI D.viF [n x n x 1095], saturated SM D.thetaS [n x n] and the
%   processing period D.i0:D.i1 (2010-2011). Used by the example and the tests.
%
%   Construction: SM has a seasonal cycle and rain pulses that dry down; VI
%   follows an exponentially smoothed SM (the relation the method assumes) plus
%   slow noise; fine VI adds a fixed spatial pattern and per-pixel deviations
%   that, like real interpolated 16-day composites, vary smoothly in time. The
%   data exercise the code; they are not a physical simulation.

rng(seed, 'twister');
T = 1095;
t = (1:T).';
season = sin(2*pi*(t - 80)/365.25);

rain = (rand(T, 1) < 0.08) .* (0.03 + 0.05*rand(T, 1));
sm = 0.20 + 0.05*season + filter(1, [1 -0.85], rain) + 0.01*randn(T, 1);
sm = min(max(sm, 0.02), 0.45);

slow = @(m) interp1((1:16:T+16).', randn(numel(1:16:T+16), m), t, 'linear');
smSmooth = filter(0.03, [1 -0.97], sm - mean(sm)) + mean(sm);
viC = 0.20 + 3.0*smSmooth + 0.01*slow(1);

pattern = 0.15*peaks(n)/max(abs(peaks(n)), [], 'all');
viF = viC.' + pattern(:) + 0.02*slow(n*n).';
viF = single(reshape(viF, n, n, T));
viF(1, end, :) = NaN;                                % a permanently missing pixel
viF(randi(n*n*T, round(0.002*n*n*T), 1)) = NaN;      % occasional gaps

smC = single(sm);
smC(rand(T, 1) < 0.25) = NaN;                        % retrieval gaps
smC(500:530) = NaN;                                  % a long gap

D.smC = smC;
D.viC = single(viC);
D.viF = viF;
D.thetaS = single(0.42 + 0.05*rand(n));
D.i0 = 366;
D.i1 = 1095;
end
