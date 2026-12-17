function inversion(base)
% Re-run the unmodified original kernel on daily 2023 and 2024 parent fields.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'),fullfile(root,'external'));
folder=fullfile(base,'optical');
for key={'NA','EU','SA','AF','AU'}
    b=key{1};
    data=load(fullfile(folder,[b '_parent.mat']));
    v=load(fullfile(folder,[b '_vi.mat']));
    assert(isequal(data.ymd(:),v.ymd(:)));
    assert(isequal(size(v.vi),[3,3,731]) && all(isfinite(v.vi),'all'));
    sm=data.sm(:);
    nd=squeeze(mean(double(v.vi),[1 2]));
    preset='simple';
    if strcmp(b,'EU'), preset='remedhus'; end
    n=365;
    assert(data.ymd(n+1)==20240101 && data.ymd(n)==20231231);
    par=smd.fit_params_profile(nd(1:n),sm(1:n),preset);
    assert(par.k<=n && all(isfinite([par.k par.alpha par.L par.R2])));
    theta=data.phi*ones(3);
    opts=smd.disagg_options('deltaVIIndex','corrected','maxSMMode','cellmax');
    original=smd.disaggregate_cell(sm,nd,v.vi,theta,par,n+1,numel(sm),opts);
    assert(all(isfinite(original),'all'));
    assert(max(abs(squeeze(mean(double(original),[1 2]))-sm(n+1:end)))<opts.biasTol);
    dates=data.ymd(n+1:end);
    save(fullfile(folder,[b '_inversion.mat']),'original','par','dates','preset','-v7');
    fprintf('%s k=%d R2=%.4f\n',b,par.k,par.R2);
end
end
