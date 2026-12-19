function run_vi_1km(base)
% Use the corrected legacy kernel on the 36 x 36 grid. No ISMN or L4 input.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'),fullfile(root,'external'));
files = dir(fullfile(base,'input_*.mat'));
assert(numel(files)==12);
opts = smd.disagg_options('deltaVIIndex','corrected','maxSMMode','cellmax');
for j = 1:numel(files)
    t = load(fullfile(base,files(j).name));
    c = t.cellid;
    n = double(t.n);
    v = t.vi;
    nd = squeeze(mean(v,[1 2]));
    sm = t.sm(:);
    assert(mod(t.ymd(n),10000)==1231 && mod(t.ymd(n+1),10000)==101);
    assert(mod(t.ymd(end-121),10000)==601 && mod(t.ymd(end),10000)==930);
    assert(size(v,1)==36 && size(v,2)==36 && size(v,3)==length(sm));
    if mod(c,1000)>400
        preset = 'remedhus';
    else
        preset = 'simple';
    end
    par = smd.fit_params_profile(nd(1:n),sm(1:n),preset);
    fit = [par.alpha,par.k,par.L,par.I,par.R2];
    assert(all(isfinite(fit)) && par.k <= n);
    r = smd.disaggregate_cell(sm,nd,v,t.phi*ones(36),par,n+1,numel(sm),opts);
    raw = double(r(:,:,end-121:end));
    assert(all(isfinite(raw),'all'));
    outside = nnz(raw<0 | raw>t.phi);
    closure = max(abs(squeeze(mean(raw,[1 2]))-sm(end-121:end)));
    fprintf('%d k=%d R2=%.4f raw closure=%.8g outside=%d\n',c,par.k,par.R2,closure,outside);
    save(fullfile(base,sprintf('original_%d.mat',c)),'fit','raw','closure','outside','preset','-v7');
end
end
