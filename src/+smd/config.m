function cfg = config(domain, res)
%CONFIG Default settings of the disaggregation pipeline.
%   cfg = smd.config(domain, res)
%     domain  'USA' (station mode, legacy USA_NEW) or 'REMEDHUS' (grid mode)
%     res     target resolution 'MED' (0.05 deg) or 'FINE' (0.01 deg);
%             'COA' (0.25 deg) is used for the coarse VI step.
%
%   Edit the returned struct (paths in particular) before calling the drivers
%   in scripts/. Defaults reproduce the 2016-2017 legacy runs.

arguments
    domain (1,:) char {mustBeMember(domain, {'USA', 'REMEDHUS'})} = 'USA'
    res (1,:) char {mustBeMember(res, {'COA', 'MED', 'FINE'})} = 'MED'
end

cfg.domain = domain;
cfg.res = res;
cfg.cellSizeCoarse = 0.25;                       % deg, AMSR-E/AMSR2 grid
cfg.cellSize = smd.cell_size(res);
cfg.nSub = round(cfg.cellSizeCoarse / cfg.cellSize);
cfg.vi = 'NDVI';

switch domain
    case 'USA'
        cfg.latLim = [24.25 49.50];
        cfg.lonLim = [-125.00 -66.75];
    case 'REMEDHUS'
        cfg.latLim = [41.00 41.75];
        cfg.lonLim = [-5.75 -5.00];
end

% Time axis of all daily inputs and the processed period
cfg.seriesStart = datetime(2009, 1, 1);
cfg.seriesEnd   = datetime(2011, 12, 31);
cfg.procStart   = datetime(2010, 1, 1);
cfg.procEnd     = datetime(2011, 12, 31);

% Folders (legacy layout: everything in the working folder)
cfg.dataDir = pwd;            % input .mat files and MODIS_VI_<RES> GeoTIFF folders
cfg.outDir  = pwd;            % outputs keep the legacy folder/file names

cfg.files.stationInfo = 'IN_SITU_STN_INFORMATION.mat';   % inform_stn_all, cols 7:8 = coarse row/col
cfg.files.smCoarse    = 'SM_COA_daily.mat';              % [rows x cols x T] coarse SM
cfg.files.obsTime     = 'OBSTIME_COA_daily.mat';         % obstime_crop [rows x cols x T]
cfg.files.thetaSGlobal = 'THETA_S.mat';                  % theta_s, global 0.05 deg
cfg.files.viCoarseGrid = 'NDVI_COA_daily.mat';           % grid mode only
cfg.files.viFineGrid   = 'NDVI_%s_daily.mat';            % grid mode only, %s = res

% MODIS VI GeoTIFFs: folder MODIS_VI_<RES>, files '*<yyyydoy>*NDVI*.tif' and
% '*<yyyydoy>*Quality*.tif'; characters 10:16 of the NDVI file name hold yyyydoy.
cfg.viTifFolder = 'MODIS_VI_%s';
cfg.viDoyChars = 10:16;
cfg.viFill = -3000;
cfg.viScale = 1e-4;
cfg.stationChunk = 100;       % stations held in memory while reading GeoTIFFs

% Parameter estimation
cfg.fit.preset = 'simple';    % station mode (a4_prepare_Parameters -> SIMPLE)
if strcmp(domain, 'REMEDHUS'), cfg.fit.preset = 'remedhus'; end
cfg.fit.refinePreset = 'minus';
cfg.fit.refineBelowR2 = 0.15;
cfg.fit.seed = [];

% Disaggregation
cfg.disagg = smd.disagg_options();

% Parallel pool size ([] = default profile, 0 = run serially)
cfg.nWorkers = [];
end
