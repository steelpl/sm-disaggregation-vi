function A = read_tif(file)
%READ_TIF Raw raster values of a GeoTIFF (no scaling, no georeference).
if exist('readgeoraster', 'file')
    A = readgeoraster(file);
elseif exist('geotiffread', 'file')
    A = geotiffread(file); %#ok<GTARD>
else
    A = imread(file);
end
end
