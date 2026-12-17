function diagnose_driver(base)
%DIAGNOSE_DRIVER Controlled replays of the archived pilot. No gauge inputs.
%   addpath('pilot'); diagnose_driver(getenv('PILOT_BASE'))
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'src'));
for rel = ["TxSON/r101c218","REMEDHUS/r069c468","REMEDHUS/r070c468"]
    folder = fullfile(base,rel);
    d = load(fullfile(folder,'daily_1km.mat'));
    c = load(fullfile(folder,'coarse.mat'));
    v = load(fullfile(folder,'vi.mat'),'vi','sampled','acq','dates');
    assert(isequal(v.dates(:),c.ymd(:)));
    n = c.nfit; k = d.par.k; last = numel(c.sm);
    assert(all(isfinite(c.sm(n-k+1:end))) && ~any(d.fallback));
    assert(isequal(c.ymd(n+1:end),d.dates(:)));
    W = sum(d.par.alpha.^(0:k-1));
    vi = v.vi;
    land = d.land;
    if ~all(land,'all')
        vi = reshape(vi,[],last);
        vi = reshape(vi(land(:),:),nnz(land),1,[]);
    end
    theta = c.phi*ones(size(vi,[1,2]));
    cases = {'replay','half','tenth','unit_weight','zero','bridge','flat_history','mean21'};
    fractions = [1,0.5,0.1,1/W,0,1,1,1];
    results = struct;
    for j = 1:numel(cases)
        name = cases{j};
        par = d.par; par.L = par.L*fractions(j);
        x = vi;
        switch name
            case 'bridge'
                % Replace only the test-year segment before the first clear
                % sample in each pixel by a line from the last fit-year day.
                % This prevents a discontinuity where the masked fit ends.
                sampled = reshape(v.sampled,[],numel(v.acq));
                sampled = sampled(land(:),:);
                tmp = reshape(x,[],last);
                for p = 1:size(tmp,1)
                    t = min(v.acq(isfinite(sampled(p,:))' & v.acq(:)>n));
                    assert(isfinite(t));
                    tmp(p,n:t) = linspace(double(tmp(p,n)),double(tmp(p,t)),t-n+1);
                end
                x = reshape(tmp,size(vi));
            case 'flat_history'
                % Keep day n to preserve the first difference on n+1.
                % Replace the other k-1 warm-up maps with uniform NDVI.
                x(:,:,n-k+1:n-1) = repmat(reshape(single(d.nd(n-k+1:n-1)),1,1,[]), ...
                    size(vi,1),size(vi,2),1);
            case 'mean21'
                % Retrospective 21-day smoothing. Freeze warm-up and the fit.
                z = movmean(vi,21,3);
                x(:,:,n+1:end) = z(:,:,n+1:end);
        end
        nd = squeeze(mean(double(x),[1 2]));
        raw = smd.disaggregate_cell(c.sm(:),nd,x,theta,par,n+1,last,d.opts);
        raw = reshape(raw,[],last-n);
        if strcmp(name,'replay')
            check = reshape(d.rawFine,[],last-n);
            assert(isequaln(raw,check(land(:),:)), 'Raw replay mismatch');
        end
        bad = (raw < 0 | raw > c.phi);
        field = raw;
        for it = find(any(bad,1))
            page = double(raw(:,it));
            lo = -max(page); hi = c.phi-min(page);
            for iter = 1:48
                shift = (lo+hi)/2;
                y = min(c.phi,max(0,page+shift));
                if mean(y) < d.coarse(it), lo = shift; else, hi = shift; end
            end
            field(:,it) = single(y);
        end
        assert(all(isfinite(field),'all') && min(field(:))>=0 && max(field(:))<=single(c.phi));
        err = max(abs(mean(double(field),1)-d.coarse(:)'));
        assert(err <= d.opts.biasTol);
        if strcmp(name,'replay')
            check = reshape(d.fine,[],last-n);
            assert(max(abs(field-check(land(:),:)),[],'all') <= 1e-7);
        end
        grid = nan(numel(land),last-n,'single');
        grid(land(:),:) = field;
        results.(name) = reshape(grid,36,36,[]);
        results.([name '_bad']) = nnz(bad);
        results.([name '_fraction']) = fractions(j);
        fprintf('%s %s gain %.5g out of range %d max closure %.3g\n', ...
            rel,name,W*par.L,nnz(bad),err);
    end
    results.dates = d.dates;
    save(fullfile(folder,'driver_replays.mat'),'-struct','results','-v7');
end
end
