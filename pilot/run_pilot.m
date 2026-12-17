function run_pilot(base, area)
%RUN_PILOT Fit with the two prior years and disaggregate the test year.
%   addpath('pilot'); run_pilot(fullfile(...), 'TxSON')
%   No station data are loaded here.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'src'),fullfile(root,'external'));
if strcmp(area,'TxSON')
    cells = {'r101c218'};
    preset = 'simple';
elseif strcmp(area,'REMEDHUS')
    cells = {'r069c468','r070c468'};
    preset = 'remedhus';
else
    error('Unknown network');
end
for c = 1:numel(cells)
    dest = fullfile(base,area,cells{c});
    D = load(fullfile(dest,'coarse.mat'));
    V = load(fullfile(dest,'vi.mat'),'vi','dates','sampled','acq');
    assert(isequal(D.ymd(:),V.dates(:)));
    D.land = isfinite(V.vi(:,:,1));
    estimate(dest,'daily_1km.mat',D,V.vi,preset);
    smoothed = smooth_composites(D,V);
    estimate(dest,'smooth_1km.mat',D,smoothed,preset);
end
end

function vi = smooth_composites(D,V)
% Sensitivity test using the repository's robust composite smoother.
% Tiles are disjoint within a half-month. Hold out the last calendar
% year when constructing the fit/warm-up cube, including at its edges.
dates = datetime(string(D.ymd(:)),'InputFormat','yyyyMMdd');
half = 24*(year(dates)-year(dates(1))) + 2*(month(dates)-1) + 1 + (day(dates)>15);
target = find(day(dates)==8 | day(dates)==23);
A = nan(36,36,numel(target),'single');
for j = 1:numel(V.acq)
    k = half(V.acq(j));
    page = A(:,:,k);
    part = V.sampled(:,:,j);
    ok = isfinite(part);
    assert(all(isnan(page(ok))));
    page(ok) = part(ok);
    A(:,:,k) = page;
end
n = D.nfit;
use = target <= n;
vi = smd.vi_to_daily(A,target,(1:numel(dates))',0);
vi(:,:,1:n) = smd.vi_to_daily(A(:,:,use),target(use),(1:n)',0);
fprintf('Smoothed NDVI range %.6g .. %.6g\n',min(vi(:)),max(vi(:)));
end

function estimate(dest,file,D,vi,preset)
    assert(isequal(size(vi),[36,36,numel(D.sm)]));
    land = D.land;
    if ~all(land,'all')
        % The kernel accepts a rectangular set of equiprobable pixels.
        % Pack only supported land cells, so excluded pixels carry no mass.
        A = reshape(vi,[],numel(D.sm));
        vi = reshape(A(land(:),:),nnz(land),1,[]);
    end
    assert(all(isfinite(vi) & vi > 0 & vi <= 1,'all'));
    sm = D.sm(:);
    nd = squeeze(mean(double(vi),[1,2]));
    n = D.nfit; t = n+1:numel(sm);
    par = smd.fit_params_profile(nd(1:n),sm(1:n),preset);
    assert(all(isfinite([par.alpha,par.k,par.L,par.I,par.R2])) && par.k <= n);
    opts = smd.disagg_options('deltaVIIndex','corrected','maxSMMode','cellmax');
    % One coarse porosity per parent, consistent with the PGMN input grid.
    thetaS = D.phi*ones(size(vi,[1,2]));
    fine = smd.disaggregate_cell(sm,nd,vi,thetaS,par,n+1,numel(sm),opts);
    proportional = smd.disaggregate_cell(sm,nd,vi,thetaS, ...
        struct('alpha',NaN,'k',NaN,'L',NaN),n+1,numel(sm),opts);
    truth = sm(t);
    active = isfinite(truth);
    assert(all(isfinite(fine(:,:,active)),'all'));
    assert(all(isnan(fine(:,:,~active)),'all'));
    closure = squeeze(mean(double(fine),[1,2]))-truth;
    worst = max(abs(closure),[],'omitnan');
    assert(worst <= opts.biasTol);
    % The original kernel can reintroduce out-of-bounds pixels during refill.
    % Keep the exact result, then project offending maps onto the bounded
    % constant-mean set. No feedback to the estimator or calibration.
    rawFine = fine;
    bad = (rawFine < 0 | rawFine > D.phi);
    repaired = squeeze(any(bad,[1,2]));
    fprintf('Raw range [%.7f, %.7f], below 0 %d above phi %d days affected %d\n', ...
        min(rawFine(:)),max(rawFine(:)),nnz(rawFine<0),nnz(rawFine>D.phi),nnz(repaired));
    for j = find(repaired(:))'
        x = double(rawFine(:,:,j));
        lo = -max(x(:)); hi = D.phi-min(x(:));
        for it = 1:48
            mid = (lo+hi)/2;
            y = min(D.phi,max(0,x+mid));
            if mean(y,'all') < truth(j), lo = mid; else, hi = mid; end
        end
        fine(:,:,j) = single(y);
    end
    closure = squeeze(mean(double(fine),[1,2]))-truth;
    worst = max(abs(closure),[],'omitnan');
    assert(worst <= opts.biasTol && ~any(fine<0 | fine>single(D.phi),'all'));
    fallback = false(numel(t),1);
    for j = 1:numel(t)
        i = t(j);
        fallback(j) = isnan(sm(i-par.k)) || ...
            smd.ci_halfwidth(sm(i-par.k+1:i)) > opts.ciHalfWidthMax;
    end
    fprintf('%s alpha %.6f k %d L %.6f I %.6f R2 %.6f\n',fullfile(dest,file), ...
        par.alpha,par.k,par.L,par.I,par.R2);
    fprintf('closure %.3g range [%.4f, %.4f] > phi %d fallback days %d\n', ...
        worst,min(fine(:)),max(fine(:)),nnz(fine>D.phi),nnz(fallback & active));
    dates = D.ymd(t); source = D.flag(t); coarse = truth;
    x0 = D.x0; y0 = D.y0; resolution = D.resolution; epsg = 6933;
    if ~all(land,'all')
        fine = expand_land(fine,land);
        rawFine = expand_land(rawFine,land);
        proportional = expand_land(proportional,land);
    end
    save(fullfile(dest,file),'fine','land','coarse','source','dates', ...
        'x0','y0','resolution','epsg','par','opts','preset','closure', ...
        'proportional','fallback','nd','rawFine','repaired','-v7');
end

function out = expand_land(field,land)
tmp = nan(numel(land),size(field,3),'single');
tmp(land(:),:) = reshape(field,nnz(land),[]);
out = reshape(tmp,36,36,[]);
end
