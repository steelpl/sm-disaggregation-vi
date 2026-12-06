function [yyyydoy, tVI, files] = vi_dates(tifDir, viName, doyChars)
%VI_DATES Composite dates and file names of the MODIS VI GeoTIFFs in a folder.
%   yyyydoy  [n x 1] composite start (yyyyddd), sorted
%   tVI      [n x 1] composite centre (datenum, start + 7.5 d) as in the legacy code
%   files    struct array with fields vi and qa (full paths)

lst = dir(fullfile(tifDir, ['*' viName '*.tif']));
if isempty(lst)
    error('smd:vi_dates:none', 'No *%s*.tif files in %s.', viName, tifDir);
end
names = char({lst.name});
yyyydoy = unique(str2num(names(:, doyChars))); %#ok<ST2NM>
yyyydoy = yyyydoy(:);

yr = floor(yyyydoy / 1000);
doy = mod(yyyydoy, 1000);
tVI = datenum(yr, 1, 1) + doy - 1 + 7.5;

files = struct('vi', cell(numel(yyyydoy), 1), 'qa', []);
for i = 1:numel(yyyydoy)
    tag = num2str(yyyydoy(i));
    v = dir(fullfile(tifDir, ['*' tag '*' viName '*.tif']));
    q = dir(fullfile(tifDir, ['*' tag '*Quality*.tif']));
    files(i).vi = fullfile(tifDir, v(1).name);
    files(i).qa = fullfile(tifDir, q(1).name);
end
end
