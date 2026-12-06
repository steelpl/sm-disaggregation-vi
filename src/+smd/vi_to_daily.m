function viDaily = vi_to_daily(vi16, tVI, tDay, nCrop)
%VI_TO_DAILY Smooth a 16-day VI cube and interpolate it to daily values.
%   viDaily = smd.vi_to_daily(vi16, tVI, tDay, nCrop)
%   vi16   [r x c x nVI] VI composites (NaN = missing) around the target cell
%   tVI    [nVI x 1] composite centre times (datenum)
%   tDay   [T x 1] target times (datenum)
%   nCrop  pixels to drop on each side after smoothing (legacy: 2*nSub)
%
%   Steps as in fun_prepare_VI.m: robust 3-D smoothn (Garcia, 2010; s = 1e-6),
%   guided filter on each composite, linear interpolation/extrapolation in time.
%   Optimisation: the cube is cropped before interpolation and all pixels are
%   interpolated in one interp1 call instead of a per-pixel loop.
%
%   Requires smoothn.m (MATLAB File Exchange #25634) on the path.

if exist('smoothn', 'file') ~= 2
    error('smd:vi_to_daily:smoothn', ...
        'smoothn.m (MATLAB File Exchange #25634) is required on the MATLAB path.');
end
if contains(which('smoothn'), fullfile('tests', 'stub')) && ~isappdata(0, 'smd_allow_stub')
    error('smd:vi_to_daily:stub', ...
        'The test stub tests/stub/smoothn.m is on the path; remove it and install smoothn.');
end

ws = warning('off', 'all');            % smoothn warns on robust iterations
cleanup = onCleanup(@() warning(ws));

s = smoothn(vi16, 1e-6, 'robust');
for i = 1:size(s, 3)
    s(:, :, i) = imguidedfilter(s(:, :, i));
end

s = s(nCrop+1:end-nCrop, nCrop+1:end-nCrop, :);
[r, c, nv] = size(s);
V = reshape(permute(s, [3 1 2]), nv, r*c);
D = interp1(tVI(:), V, tDay(:), 'linear', 'extrap');
viDaily = single(permute(reshape(D, numel(tDay), r, c), [2 3 1]));
end
