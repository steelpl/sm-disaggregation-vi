function opts = disagg_options(varargin)
%DISAGG_OPTIONS Options of smd.disaggregate_cell (defaults reproduce the legacy run).
%   ciHalfWidthMax  coarse-SM CI half-width above which the model step is skipped (0.2)
%   biasTol         convergence tolerance of the mean-matching loop (1e-4)
%   biasStep        shift applied per inner iteration (1e-3)
%   biasMaxIter     outer iterations before giving up (100)
%   deltaVIIndex    'legacy'    : dVI taken at the loop counter t (as in all legacy
%                                 versions; see docs/KNOWN_ISSUES.md, issue 1)
%                   'corrected' : dVI taken at the processed date
%   maxSMMode       'legacy'    : scalar bound = theta_s of the last fine pixel
%                   'cellmax'   : scalar bound = max theta_s within the cell

opts = struct('ciHalfWidthMax', 0.2, 'biasTol', 1e-4, 'biasStep', 1e-3, ...
    'biasMaxIter', 100, 'deltaVIIndex', 'legacy', 'maxSMMode', 'legacy');
for i = 1:2:numel(varargin)
    name = varargin{i};
    if ~isfield(opts, name)
        error('smd:disagg_options:unknown', 'Unknown option "%s".', name);
    end
    opts.(name) = varargin{i+1};
end
end
