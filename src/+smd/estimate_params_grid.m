function P = estimate_params_grid(cfg)
%ESTIMATE_PARAMS_GRID GA parameters for every coarse cell of the grid (grid mode).
%   Replaces REMEDHUS/Max_Rsquared_test/a4_prepare_Parameters.m. Saves the legacy
%   files opt_decay_all.mat, opt_k_all.mat, LP_coarse_all.mat, maxFit_all.mat and
%   I_all.mat (single [rows x cols]) and returns them in struct P.
%   Optimisation: vectorised GA cost and parfor over cells (legacy: serial loop
%   over cells with GA-internal parallelism and plotting).

smC = smd.load_var(fullfile(cfg.dataDir, cfg.files.smCoarse));
viC = smd.load_var(fullfile(cfg.dataDir, cfg.files.viCoarseGrid));
[nr, nc, nt] = size(smC);
S = reshape(double(smC), nr*nc, nt).';
V = reshape(double(viC), nr*nc, nt).';
preset = cfg.fit.preset;
seed = cfg.fit.seed;

out = nan(nr*nc, 5);
if smd.start_pool(cfg.nWorkers)
    parfor j = 1:nr*nc
        out(j, :) = fit_cell(V(:, j), S(:, j), preset, seed, j);
    end
else
    for j = 1:nr*nc
        out(j, :) = fit_cell(V(:, j), S(:, j), preset, seed, j);
    end
end

names = {'opt_decay_all', 'opt_k_all', 'LP_coarse_all', 'maxFit_all', 'I_all'};
for m = 1:5
    v.(names{m}) = single(reshape(out(:, m), nr, nc));
    save(fullfile(cfg.outDir, [names{m} '.mat']), '-struct', 'v', names{m}, '-v7.3');
    P.(names{m}) = v.(names{m});
    v = rmfield(v, names{m});
end
end

function x = fit_cell(vi, sm, preset, seed, j)
if ~isempty(seed), seed = seed + j; end
p = smd.fit_params_ga(vi, sm, preset, 'Seed', seed);
x = [p.alpha, p.k, p.L, p.R2, p.I];
end
