function useParallel = start_pool(nWorkers)
%START_POOL Open a parallel pool if requested and available.
%   nWorkers = [] uses the default profile size, 0 runs serially.
useParallel = false;
if isequal(nWorkers, 0) || ~license('test', 'Distrib_Computing_Toolbox') ...
        || isempty(ver('parallel'))
    return
end
pool = gcp('nocreate');
if isempty(pool)
    if isempty(nWorkers), parpool('local'); else, parpool('local', nWorkers); end
elseif ~isempty(nWorkers) && pool.NumWorkers ~= nWorkers
    delete(pool);
    parpool('local', nWorkers);
end
useParallel = true;
end
