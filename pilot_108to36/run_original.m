function run_original(base, blocks)
%RUN_ORIGINAL Apply the repository's 1-km pilot kernel to a 3-by-3 grid.
% No 36-km SM target or source flag enters this step.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'),fullfile(root,'external'));
if nargin < 2, blocks = {'TX_W','TX_E','ES_W','ES_E'}; end
for i = 1:numel(blocks)
    name = blocks{i};
    dest = fullfile(base,name);
    if startsWith(name,'TX')
        preset = 'simple';
    else
        preset = 'remedhus';
    end
    d = load(fullfile(dest,'parent.mat'));
    v = load(fullfile(dest,'vegetation.mat'));
    assert(isequal(v.ymd(:),d.ymd(:)) && isequal(size(v.vi),[3,3,numel(d.sm)]));
    assert(all(isfinite(v.vi) & v.vi>0 & v.vi<=1,'all'));
    nd = squeeze(mean(double(v.vi),[1,2]));
    sm = d.sm(:);
    n = d.nfit;
    assert(all(d.ymd(1:n) < 20240101) && d.ymd(n+1) == 20240101);
    par = smd.fit_params_profile(nd(1:n),sm(1:n),preset);
    assert(all(isfinite([par.alpha,par.k,par.L,par.I,par.R2])) && par.k <= n);
    opts = smd.disagg_options('deltaVIIndex','corrected','maxSMMode','cellmax');
    theta = d.phi*ones(3);
    original = smd.disaggregate_cell(sm,nd,v.vi,theta,par,n+1,numel(sm),opts);
    proportional = smd.disaggregate_cell(sm,nd,v.vi,theta, ...
        struct('alpha',NaN,'k',NaN,'L',NaN),n+1,numel(sm),opts);
    assert(all(isfinite(original),'all') && all(isfinite(proportional),'all'));
    residual = squeeze(mean(double(original),[1,2])) - sm(n+1:end);
    assert(max(abs(residual)) <= opts.biasTol);
    fallback = false(numel(sm)-n,1);
    for t = n+1:numel(sm)
        fallback(t-n) = isnan(sm(t-par.k)) || ...
            smd.ci_halfwidth(sm(t-par.k+1:t)) > opts.ciHalfWidthMax;
    end
    gain = par.L*sum(par.alpha.^(0:par.k-1));
    dates = d.ymd(n+1:end);
    fprintf('%s k %d gain %.6f R2 %.6f raw violations %d fallback %d\n', ...
        name,par.k,gain,par.R2,nnz(original<0 | original>d.phi),nnz(fallback));
    save(fullfile(dest,'original.mat'),'original','proportional','par','preset', ...
        'gain','dates','fallback','-v7');
end
end
