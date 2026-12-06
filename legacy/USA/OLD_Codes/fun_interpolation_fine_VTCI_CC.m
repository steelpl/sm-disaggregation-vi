function fun_interpolation_fine_VTCI_CC(i, fileList, LST,CC,VI,inputFolder,outputFolder)

cellSizeCoarse = 0.25; % in degree
cellSizeFine = 0.002604344781574; % in degree
cellSizeRatio =cellSizeCoarse/cellSizeFine;
noCells = round(cellSizeRatio);

checkFileName = char(fileList{i,1});

formatSpec = '%s %s';
Details = textscan(checkFileName, formatSpec,...
    'Delimiter', '.');
formatSpec = '%s %d32 %s %d32';
Details = textscan(char(Details{1, 1}), formatSpec,...
    'Delimiter', '_');

ROW_no = double(Details{1,2}); COL_no = double(Details{1,4});

if isnan(CC(ROW_no,COL_no)) == 1
    return
end

load(['VmaxTminT_',VI,'_CC_1.mat']); VT1 = VT;
load(['VmaxTminT_',VI,'_CC_2.mat']); VT2 = VT;
load(['VmaxTminT_',VI,'_CC_3.mat']); VT3 = VT;
load(['VmaxTminT_',VI,'_CC_4.mat']); VT4 = VT;

eval(['VT =','[','VT', num2str(CC(ROW_no,COL_no)),'];']);

fullFileName = [inputFolder,'/',checkFileName];
load(fullFileName); % vi_fine_daily

tempLstAll = LST(ROW_no,COL_no,:); tempLstAll = tempLstAll(:);
clear LST;

vtci_fine = single(NaN*ones(size(vi_fine_daily)));
for dateIdx = 1:size(vi_fine_daily,3)
    tic
    disp(['ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),' : ',...
        num2str(dateIdx),' / ', num2str(size(vi_fine_daily,3))]);
    for row  = 1:noCells
        for col = 1:noCells
            tempVi = vi_fine_daily(row,col,dateIdx);
            tempLst = tempLstAll(dateIdx, :);
            
            if isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                
                vi = VT(:,1); minLST = VT(:,2); maxLST = VT(:,3);
                minTemp = interp1(vi, minLST, tempVi);
                maxTemp = interp1(vi, maxLST, tempVi);
                
                vtci_fine(row,col,dateIdx) = (maxTemp - tempLst)/(maxTemp-minTemp);
                
            end
        end
    end
    toc
end

save_filename = [outputFolder,'/',...
    'ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),'.mat'];
save(save_filename,'vtci_fine','-v7.3');

end