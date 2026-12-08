function D = make_synthetic(n, seed)
%MAKE_SYNTHETIC Synthetic data for the tests (wrapper of smd.synthetic_cell).
D = smd.synthetic_cell(n, seed);
end
