load('Results_REMEDHUS_MED.mat')

for i = 1:size(Dataset_all,1)
    
    x = Dataset_all{i, 34}(:,1); % date
    y1 = Dataset_all{i, 34}(:,2); % in-situ
    y2 = Dataset_all{i, 34}(:,3); % CCI SM
    
    scatter(x, y1)
    hold on
    scatter(x, y2)
    hold off
    
    close all
end