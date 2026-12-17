function cover(resources, base)
%COVER Extract the 2022 IGBP majority label from the local MODIS CMG archive.
f=dir(fullfile(resources,'MCD12C1.A2022001.061.*.hdf'));
assert(isscalar(f))
path=fullfile(resources,f.name);
info=hdfinfo(path,'eos');
assert(strcmp(info.Grid(1).DataFields(1).Name,'Majority_Land_Cover_Type_1'));
lc=hdfread(path,'MOD12C1','Fields','Majority_Land_Cover_Type_1');
if iscell(lc), lc=lc{1}; end
assert(isequal(size(lc),[3600 7200]) && isa(lc,'uint8'))
fprintf('Land cover values: '); disp(unique(lc(:))')
save(fullfile(base,'cover.mat'),'lc','-v7');
end
