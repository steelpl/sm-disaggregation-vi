function replay(base, pgmn)
% Recover local drydown slopes using the Texas M1 procedure and production code.
addpath(fullfile(pgmn,'matlab'));
addpath(fullfile(pgmn,'nc_training'));
c = nc_config();
assert(c.fitEnd == datetime(2022,5,31));
c.out = fullfile(fileparts(fileparts(base)),'PGMN_Gapfill_EASE36','product_training_v1');
a = load(fullfile(c.out,'grid.mat'),'phi');
files = dir(fullfile(base,'source_*_private.mat'));
assert(~isempty(files));
for j = 1:numel(files)
    v = load(fullfile(base,files(j).name));
    fitOne(v,c,base,a.phi);
end
end

function fitOne(v,c,base,allPhi)
phi = allPhi(floor(double(v.cell)/1000),mod(double(v.cell),1000));
assert(single(v.phi) == phi);
Z = single(v.Z);
alpha = single(v.alpha);
beta = c.beta(find(abs(c.beta-double(v.beta)) < 1e-6,1));
y = double(v.y(:));
rain = double(v.rain(:));
assert(numel(y) == numel(c.date) && all(isfinite(rain)));
use = c.date <= c.fitEnd;
% Implement the trainingLimbs selection of the production nc_fit_wbm.
obs = y(use);
idx = find(isfinite(obs));
q = obs(idx);
idx(find(abs(diff(q)) <= .01*range(q))+1) = [];
i = idx(1:end-1);
j = idx(2:end);
gap = j-i;
total = cumsum(rain(use));
ok = total(j)-total(i) <= .5 & gap <= 4 & obs(i)>obs(j) & obs(i)<=phi & obs(j)<=phi;
% Keep every interval in a run of two or more valid intervals.
keep = ok & ([false;ok(1:end-1)] | [ok(2:end);false]);
nSeg = sum(diff([false;keep])==1);
nLimb = nnz(keep);
assert((nSeg>=10 && nLimb>=30) || (nSeg>=5 && nLimb>=60));
x = obs(i(keep));
dy = (x-obs(j(keep)))./gap(keep);
p1 = single(min(x));
p2 = single(max(x));
coef = single(wbm_quantreg(x,dy,beta,1));
slope = coef(1);
intercept = coef(2);
assert(p1 > .02 && p1 < p2 && p2 <= phi);
first = find(isfinite(y),1);
trace = nan(size(y),'single');
trace(first) = single(y(first));
for t = first+1:numel(y)
    prev = trace(t-1);
    if prev < p1
        loss = (prev-.02)*(slope*p1+intercept)/(p1-.02);
    elseif prev >= p2
        loss = slope*p2+intercept+alpha*(prev-p2);
    else
        loss = slope*prev+intercept;
    end
    trace(t) = max(single(.02),min(phi,prev+single(rain(t))/Z-loss));
end
target = v.archive(:);
assert(isequal(isfinite(trace),isfinite(target)));
maxErr = max(abs(trace(first:end)-target(first:end)));
fprintf('Cell %d, segments %d, intervals %d, p1 %.8g, p2 %.8g, slope %.10g, intercept %.10g, replay error %.8g\n', ...
        v.cell,nSeg,nLimb,p1,p2,slope,intercept,maxErr);
assert(maxErr < 2e-6,'Mismatch to stored WBM. Check version and dates.');
save(fullfile(base,sprintf('loss_%d_private.mat',v.cell)),'Z','alpha','beta','phi','p1','p2','slope','intercept', ...
     'trace','nSeg','nLimb','maxErr','-v7');
end
