function thetaS = crop_theta_s(thetaGlobal, cfg)
%CROP_THETA_S Saturated SM on the target grid of the study domain.
%   Legacy (a0_prepare_thetaSM.m): imresize(theta_s, 0.05/cellSize) of the global
%   0.05-deg field (bicubic), then cropping to the domain. For up-sampling the
%   field is cropped first (with a margin wider than the bicubic kernel), which
%   gives identical values without building a global 0.01-deg array (~5 GB).

srcRes = 0.05;
scale = srcRes / cfg.cellSize;
rows = round((90 - cfg.latLim(2)) / cfg.cellSize) + 1 : round((90 - cfg.latLim(1)) / cfg.cellSize);
cols = round((180 + cfg.lonLim(1)) / cfg.cellSize) + 1 : round((180 + cfg.lonLim(2)) / cfg.cellSize);

if scale <= 1 || abs(scale - round(scale)) > 1e-9
    big = imresize(thetaGlobal, scale);
    thetaS = big(rows, cols);
    return
end

scale = round(scale);
margin = 8;                                      % source pixels (bicubic support = 2)
[H, W] = size(thetaGlobal);
r0 = max(1, floor((rows(1) - 1) / scale) + 1 - margin);
r1 = min(H, ceil(rows(end) / scale) + margin);
c0 = max(1, floor((cols(1) - 1) / scale) + 1 - margin);
c1 = min(W, ceil(cols(end) / scale) + margin);

sub = imresize(thetaGlobal(r0:r1, c0:c1), scale);
thetaS = sub(rows - (r0 - 1) * scale, cols - (c0 - 1) * scale);
end
