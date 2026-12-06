function f = cell_file(folder, row, col)
%CELL_FILE Legacy per-cell file name <folder>/ROW_<r>_COL_<c>.mat.
f = fullfile(folder, sprintf('ROW_%d_COL_%d.mat', row, col));
end
