function [maxValue, minValue] = fun_value_range(row,col,no_neigh, ValueMtx)

row_start = row - no_neigh; row_start(row_start<1) = 1;
row_end = row + no_neigh; row_end(row_end>101) = 101;

col_start = col - no_neigh; col_start(col_start<1) = 1;
col_end = col + no_neigh; col_end(col_end>233) = 233;

value_temp = ValueMtx(row_start:row_end,col_start:col_end,:); value_temp = value_temp(:);

maxValue = max(value_temp);
minValue = min(value_temp);

end

