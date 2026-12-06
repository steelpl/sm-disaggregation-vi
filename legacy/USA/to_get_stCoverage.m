function coverage_all = to_get_stCoverage(input_datasets)

noStation = size(input_datasets,1); 
timeCov = cell2mat(input_datasets(:,29)); timeCov = nanmean(timeCov);

coverage_all = [noStation, timeCov];

end

