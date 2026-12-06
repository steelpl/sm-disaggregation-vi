function results = run_tests()
%RUN_TESTS Run the equivalence tests and print a summary.
here = fileparts(mfilename('fullpath'));
addpath(here);
results = runtests(fullfile(here, 'test_equivalence.m'));
disp(table(results));
fprintf('\nPassed %d / %d (incomplete %d)\n', sum([results.Passed]), numel(results), ...
    sum([results.Incomplete]));
end
