function make_banner(outFile)
%MAKE_BANNER Draw the README banner: coarse SM + fine NDVI -> fine SM.
%   make_banner() writes docs/figures/banner.png. Synthetic data for a block
%   of 3 x 3 coarse cells (0.25 deg) disaggregated to 0.01 deg (25 x 25 fine
%   pixels per cell) with the package code; parameters are fitted per cell.
%   Base MATLAB only; takes about 20 s.

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'src'));
if nargin < 1, outFile = fullfile(here, 'figures', 'banner.png'); end

%% Synthetic inputs
base = smd.synthetic_cell(25, 21);              % coarse SM/VI series, 2009-2011
n = 25; nc = 3; N = n*nc; T = numel(base.smC);
season = sin(2*pi*((1:T) - 80)/365.25);

rng(5, 'twister');
g = exp(-((-15:15).^2)/(2*6^2)); g = g/sum(g);
P = conv2(g, g, randn(N + 30), 'valid');        % smooth vegetation pattern, N x N
P = 0.12 * P / max(abs(P(:)));

smFine = nan(N, N, 'single');
smCoarse = nan(N, N);
viFineMap = nan(N, N);
dates = datetime(2009, 1, 1) + caldays(0:T-1);
for i = 1:nc
    for j = 1:nc
        rr = (i-1)*n + (1:n);  cc = (j-1)*n + (1:n);
        Pc = P(rr, cc);
        off = mean(Pc(:));
        viC = base.viC - 0.35 + single(off);    % keep NDVI in a realistic range
        smC = base.smC + single(0.5*off);       % greener cells are wetter
        dev = Pc - off;                          % within-cell pattern
        amp = reshape(1 + 0.5*season, 1, 1, T);  % greener pixels green up more
        viF = single(reshape(viC, 1, 1, T) + dev .* amp);   % smooth in time, like interpolated composites
        thetaS = single(0.45*ones(n));
        par = smd.fit_params_ga(double(viC), double(smC), 'simple', 'Solver', 'profile');
        sm = smd.disaggregate_cell(smC, viC, viF, thetaS, par, base.i0, base.i1);
        if i == 1 && j == 1
            dProc = dates(base.i0:base.i1);
            ok = find(~isnan(base.smC(base.i0:base.i1)));
            [~, k] = min(abs(dProc(ok) - datetime(2011, 7, 1)));
            day = ok(k);                         % processed-day index shown
        end
        smFine(rr, cc) = sm(:, :, day);
        smCoarse(rr, cc) = smC(base.i0 + day - 1);
        viFineMap(rr, cc) = viF(:, :, base.i0 + day - 1);
    end
end

%% Figure
fs = [13 12 11];                                 % title, label, tick (pt)
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 10.5 4.2]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'loose', 'Padding', 'loose');
smLim = [min([smCoarse(:); double(smFine(:))]) max([smCoarse(:); double(smFine(:))])];
greens = interp1([0 1], [0.96 0.96 0.86; 0.05 0.38 0.15], linspace(0, 1, 256));

ax = gobjects(1, 3);
data = {smCoarse, viFineMap, double(smFine)};
ttl = {'Coarse soil moisture (0.25 deg)', 'Fine-scale NDVI (0.01 deg)', ...
       'Disaggregated soil moisture (0.01 deg)'};
cbl = {'m^3 m^{-3}', 'NDVI', 'm^3 m^{-3}'};
for p = 1:3
    ax(p) = nexttile(tl);
    imagesc(ax(p), data{p});
    axis(ax(p), 'image'); set(ax(p), 'XTick', [], 'YTick', [], 'Box', 'on');
    hold(ax(p), 'on');
    for b = n + 0.5 : n : N - n + 0.5           % coarse cell boundaries
        plot(ax(p), [b b], [0.5 N + 0.5], 'w-', 'LineWidth', 1.2);
        plot(ax(p), [0.5 N + 0.5], [b b], 'w-', 'LineWidth', 1.2);
    end
    hold(ax(p), 'off');
    if p == 2
        colormap(ax(p), greens);
    else
        colormap(ax(p), parula(256)); clim(ax(p), smLim);
    end
    cb = colorbar(ax(p), 'southoutside');
    cb.Label.String = cbl{p}; cb.Label.FontSize = fs(2); cb.FontSize = fs(3);
    title(ax(p), ttl{p}, 'FontSize', fs(1), 'FontWeight', 'normal');
end
drawnow;

% '+' and arrow between the panels
p1 = ax(1).Position; p2 = ax(2).Position; p3 = ax(3).Position;
ymid = p1(2) + p1(4)/2;
annotation(fig, 'textbox', [(p1(1)+p1(3)+p2(1))/2 - 0.02, ymid - 0.05, 0.04, 0.1], ...
    'String', '+', 'FontSize', 26, 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
annotation(fig, 'arrow', [p2(1)+p2(3)+0.008, p3(1)-0.008], [ymid ymid], ...
    'LineWidth', 2.5, 'HeadWidth', 14, 'HeadLength', 12);

c = corrcoef(viFineMap(:), double(smFine(:)), 'Rows', 'complete');
exportgraphics(fig, outFile, 'Resolution', 200, 'BackgroundColor', 'white', 'Padding', 12);
fprintf('Saved %s (day %s); NDVI %.2f-%.2f; fine SM %.3f-%.3f; corr(fine SM, NDVI) = %.2f\n', outFile, string(dProc(day), 'yyyy-MM-dd'), ...
    min(viFineMap(:)), max(viFineMap(:)), min(smFine(:)), max(smFine(:)), c(1, 2));
end
