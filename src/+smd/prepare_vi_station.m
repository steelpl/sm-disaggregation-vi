function prepare_vi_station(cfg)
%PREPARE_VI_STATION Daily VI around each station cell -> <VI>_<RES>/ROW_r_COL_c.mat.
%   Replaces a2_prepare_VI.m / fun_prepare_VI.m (one call per resolution: set
%   cfg.res to 'COA', 'MED' and 'FINE' in turn).
%
%   Optimisation vs legacy:
%     * each GeoTIFF (VI and QA) is read once per chunk of stations instead of
%       once per station (the legacy parfor re-read the full CONUS raster for
%       every station and composite);
%     * QA decoding uses bit operations instead of dec2bin/bin2dec strings;
%     * OBSTIME_COA_daily.mat is loaded once, not inside every parfor iteration;
%     * temporal interpolation is vectorised (smd.vi_to_daily).
%   Output variable and file names are unchanged (vi_daily, single).

n = cfg.nSub;
w = 5 * n;                                      % 5 x 5 coarse cells around the station
cells = smd.station_cells(cfg);
nC = size(cells, 1);

tifDir = fullfile(cfg.dataDir, sprintf(cfg.viTifFolder, cfg.res));
[~, tVI, files] = smd.vi_dates(tifDir, cfg.vi, cfg.viDoyChars);
nD = numel(files);

obst = smd.load_var(fullfile(cfg.dataDir, cfg.files.obsTime), 'obstime_crop');
tStart = datenum(cfg.seriesStart);

outDir = fullfile(cfg.outDir, [cfg.vi '_' cfg.res]);
if ~exist(outDir, 'dir'), mkdir(outDir); end
useParallel = smd.start_pool(cfg.nWorkers);

chunks = 1:cfg.stationChunk:nC;
for c0 = chunks
    idx = c0 : min(nC, c0 + cfg.stationChunk - 1);
    m = numel(idx);
    rows = (cells(idx, 1) - 3) * n + (1:w);     % m x w
    cols = (cells(idx, 2) - 3) * n + (1:w);
    cubes = repmat({nan(w, w, nD, 'single')}, m, 1);

    for d = 1:nD
        qa = smd.read_tif(files(d).qa);
        vi = smd.read_tif(files(d).vi);
        for j = 1:m
            q = qa(rows(j, :), cols(j, :));
            v = single(vi(rows(j, :), cols(j, :)));
            v(v == cfg.viFill | ~smd.modis_vi_qc(q)) = NaN;
            v = v * cfg.viScale;
            v(v < 0) = NaN;
            cubes{j}(:, :, d) = v;
        end
    end
    fprintf('%s %s: composites read for stations %d-%d of %d\n', ...
        cfg.vi, cfg.res, idx(1), idx(end), nC);

    tObs = cell(m, 1);
    for j = 1:m
        tObs{j} = smd.obs_time_fill(squeeze(obst(cells(idx(j), 1), cells(idx(j), 2), :)), tStart);
    end
    rc = cells(idx, :);
    if useParallel
        parfor j = 1:m
            save_vi(outDir, rc(j, :), smd.vi_to_daily(cubes{j}, tVI, tObs{j}, 2*n));
        end
    else
        for j = 1:m
            save_vi(outDir, rc(j, :), smd.vi_to_daily(cubes{j}, tVI, tObs{j}, 2*n));
        end
    end
end
end

function save_vi(outDir, rc, vi_daily) %#ok<INUSD>
save(smd.cell_file(outDir, rc(1), rc(2)), 'vi_daily', '-v7.3');
end
