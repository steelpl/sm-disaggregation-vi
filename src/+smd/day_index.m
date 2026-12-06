function [i0, i1, tDay] = day_index(cfg)
%DAY_INDEX Indices of the processing period within the daily series.
%   Replaces FUN_GenDateList look-ups of the legacy code.
tDay = (cfg.seriesStart:cfg.seriesEnd).';
i0 = days(cfg.procStart - cfg.seriesStart) + 1;
i1 = days(cfg.procEnd - cfg.seriesStart) + 1;
end
