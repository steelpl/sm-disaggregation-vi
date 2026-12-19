function run_original_l4(base)
% Original repository VI inversion on sixteen cells. No child moisture here.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'),fullfile(root,'external'));
files = dir(fullfile(base,'coarse_*.mat'));
assert(numel(files)==11);
opts = smd.disagg_options('deltaVIIndex','corrected','maxSMMode','cellmax');
for j = 1:numel(files)
    d = load(fullfile(base,files(j).name));
    c = d.cellid;
    if mod(c,1000)>400
        preset = 'remedhus';
    else
        preset = 'simple';
    end
    n = double(d.n);
    nd = squeeze(mean(d.vi,[1 2]));
    assert(isequal(size(d.vi),[4,4,numel(nd)]));
    assert(d.ymd(n)==20231231 && d.ymd(n+1)==20240101);
    assert(isequal(d.sm(1:n,1),d.sm(1:n,2)));
    par = smd.fit_params_profile(nd(1:n),d.sm(1:n,2),preset);
    assert(all(isfinite([par.alpha par.k par.L par.I par.R2])) && par.k <= n);
    fit = [par.alpha par.k par.L par.I par.R2];
    test = find(d.ymd>=20240601 & d.ymd<=20240930);
    assert(numel(test)==122);
    original = nan(4,4,122,2);
    proportional = original;
    fallback = false(122,2);
    for k = 1:2
        sm = d.sm(:,k);
        raw = smd.disaggregate_cell(sm,nd,d.vi,d.phi*ones(4),par,n+1,numel(nd),opts);
        orig = double(raw(:,:,test-n));
        prop = smd.disaggregate_cell(sm,nd,d.vi,d.phi*ones(4), ...
            struct('alpha',NaN,'k',NaN,'L',NaN),n+1,numel(nd),opts);
        original(:,:,:,k) = orig;
        proportional(:,:,:,k) = double(prop(:,:,test-n));
        for t = 1:122
            day = test(t);
            fallback(t,k) = smd.ci_halfwidth(sm(day-par.k+1:day)) > opts.ciHalfWidthMax;
        end
    end
    assert(all(isfinite(original),'all') && all(isfinite(proportional),'all'));
    raw_error = max(abs(squeeze(mean(original,[1,2]))-d.sm(test,:)),[],'all');
    outside = nnz(original<0 | original>d.phi);
    fprintf('%d k=%d R2=%.4f raw closure=%.8g outside=%d\n',c,par.k,par.R2,raw_error,outside);
    save(fullfile(base,sprintf('vi_output_%d.mat',c)), ...
        'original','proportional','fit','preset','fallback','raw_error','outside','-v7');
end
end
