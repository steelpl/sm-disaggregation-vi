function [cells, info] = station_cells(cfg)
%STATION_CELLS Unique coarse (row, col) cells containing in-situ stations.
info = smd.load_var(fullfile(cfg.dataDir, cfg.files.stationInfo), 'inform_stn_all');
cells = unique(cell2mat(info(:, 7:8)), 'rows');
end
