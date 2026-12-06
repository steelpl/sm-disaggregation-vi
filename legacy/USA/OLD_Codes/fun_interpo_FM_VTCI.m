function fun_interpo_FM_VTCI(i, fileList, LST,CC,RES, VI,inputFolder,outputFolder)

cellSizeCoarse = 0.25; % in degree

if strcmp(RES,'FINE') == 1 % fine spatial resolution = 250m
    cellSizeFine = 0.002604344781574; % in degree
elseif strcmp(RES,'MED') == 1 % medium spatial resolution = 1km
    cellSizeFine = 0.01; % in degree
end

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
load(fullFileName);  var_name = whos('-file',fullFileName);
var_name = var_name.name; eval(['vi = ',var_name,';']); eval(['clear ',var_name,';']);

tempLstAll = LST(ROW_no,COL_no,:); tempLstAll = tempLstAll(:);
clear LST;

vtci = single(NaN*ones(size(vi_fine_daily)));
for dateIdx = 1:size(vi_fine_daily,3)
    tic
    disp(['ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),' : ',...
        num2str(dateIdx),' / ', num2str(size(vi_fine_daily,3))]);
    for row  = 1:noCells
        for col = 1:noCells
            tempVi = vi(row,col,dateIdx);
            tempLst = tempLstAll(dateIdx, :);
            
            if isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                
                tempvi = VT(:,1); minLST = VT(:,2); maxLST = VT(:,3);
                minTemp = interp1(tempvi, minLST, tempVi);
                maxTemp = interp1(tempvi, maxLST, tempVi);
                
                vtci(row,col,dateIdx) = (maxTemp - tempLst)/(maxTemp-minTemp);
                
            end
        end
    end
    toc
end

save_filename = [outputFolder,'/',...
    'ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),'.mat'];
save(save_filename,'vtci','-v7.3');

end