function d = cell_size(res)
%CELL_SIZE Grid spacing (deg) of a resolution code.
switch upper(res)
    case 'COA',  d = 0.25;
    case 'MED',  d = 0.05;
    case 'FINE', d = 0.01;
    otherwise, error('smd:cell_size:unknown', 'Unknown resolution "%s".', res);
end
end
