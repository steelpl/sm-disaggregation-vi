function fun_interpo_FM_VTCI(i, fileList, LST,RES, VI,VTYP,STYP,CC_fill,...
    inputFolder,outputFolder)

if strcmp(STYP,'_fill') == 1
    endName = [STYP,'.mat'];
else
    endName = '.mat';
end

load('coastline_map.mat'); coastline_map = coastline_map(163:263,221:453);
load('ESACCI-SOILMOISTURE-TOPOGRAPHIC_COMPLEXITY.mat'); % 'tc'
tc = tc(163:263,221:453);
load('ESACCI-SOILMOISTURE-WETLAND_FRACTION.mat'); % 'wf'
wf = wf(163:263,221:453);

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

filePath = [inputFolder,'/','ROW_', num2str(ROW_no),'_COL_',num2str(COL_no),'.mat'];
file_exist_input = exist(filePath, 'file');

filePath = [outputFolder,'/', 'ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),'.mat'];
file_exist_output = exist(filePath, 'file');

tc_stn = tc(ROW_no, COL_no);
wf_stn = wf(ROW_no, COL_no);
coastline_map_stn = coastline_map(ROW_no, COL_no);

if file_exist_input == 0 || file_exist_output == 2 ||...
        tc_stn >=10 || wf_stn >= 10 || coastline_map_stn ~= 1
    return
end

if strcmp(VTYP,'_ALL') == 1    
    load(['VmaxTminT_',VI,VTYP,endName]); % VT
    tempVT = VT(:);
    clear VT;    

elseif strcmp(VTYP,'_GRID') == 1    
    load(['VmaxTminT_',VI,VTYP,endName]); % VT
    tempVT = VT(ROW_no,COL_no,:); tempVT = tempVT(:);
    clear VT;    
    
elseif strcmp(VTYP,'_CC') == 1
    CC_pt = CC_fill(ROW_no,COL_no);
    
    if isnan(CC_pt) == 1
        return
    end
    
    load(['VmaxTminT_',VI,VTYP,'_1',endName]); VT1 = VT;
    load(['VmaxTminT_',VI,VTYP,'_2',endName]); VT2 = VT;
    load(['VmaxTminT_',VI,VTYP,'_3',endName]); VT3 = VT;
    load(['VmaxTminT_',VI,VTYP,'_4',endName]); VT4 = VT;
    
    eval(['VT =','[','VT', num2str(CC_pt),'];']);    
    
    VT = VT(:);
    
elseif strcmp(VTYP,'_INT') == 1
    load(['VmaxTminT_',VI,VTYP,endName]); % VT
    tempVT = VT(ROW_no,COL_no,:); tempVT = tempVT(:); tempVT = reshape(tempVT,[],3);
    [any_nan_rows, ~] = find(isnan(tempVT));
    tempVT(any_nan_rows,:) = [];
    clear VT;    
    
    if size(tempVT,1) < 2
        return
    end
    
end

fullFileName = [inputFolder,'/',checkFileName];
load(fullFileName);  var_name = whos('-file',fullFileName);
var_name = var_name.name; eval(['MODISVI = ',var_name,';']); eval(['clear ',var_name,';']);

tempLstAll = LST(ROW_no,COL_no,:); tempLstAll = tempLstAll(:);
clear LST;

vtci = single(NaN*ones(size(MODISVI)));

if strcmp(VTYP,'_ALL') == 1 % whole area-derived TVDI
    
    for dateIdx = 1:size(MODISVI,3)
        tic
        disp(['ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),' : ',...
            num2str(dateIdx),' / ', num2str(size(MODISVI,3))]);
        for row  = 1:noCells
            for col = 1:noCells
                tempVi = MODISVI(row,col,dateIdx);
                tempLst = tempLstAll(dateIdx, :);
                
                if isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                    
                    minTemp = tempVT(1,1) + tempVT(2,1)*tempVi;
                    maxTemp = tempVT(3,1) + tempVT(4,1)*tempVi;
                    
                    tempValue = (maxTemp - tempLst)/(maxTemp-minTemp);
                    
                    if tempValue > 1 tempValue = 1; end
                    if tempValue < 0 tempValue = 0; end
                    
                    vtci(row,col,dateIdx) = tempValue;
                    
                end
            end
        end
        toc
    end
    
elseif strcmp(VTYP,'_GRID') == 1 % grid-derived TVDI
    
    for dateIdx = 1:size(MODISVI,3)
        tic
        disp(['ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),' : ',...
            num2str(dateIdx),' / ', num2str(size(MODISVI,3))]);
        for row  = 1:noCells
            for col = 1:noCells
                tempVi = MODISVI(row,col,dateIdx);
                tempLst = tempLstAll(dateIdx, :);
                
                if isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                    
                    minTemp = tempVT(1,1) + tempVT(2,1)*tempVi;
                    maxTemp = tempVT(3,1) + tempVT(4,1)*tempVi;
                    
                    tempValue = (maxTemp - tempLst)/(maxTemp-minTemp);
                    
                    if tempValue > 1 tempValue = 1; end
                    if tempValue < 0 tempValue = 0; end
                    
                    vtci(row,col,dateIdx) = tempValue;
                    
                end
            end
        end
        toc
    end
    
elseif strcmp(VTYP,'_CC') == 1 % climate classification-derived TVDI
    
    for dateIdx = 1:size(MODISVI,3)
        tic
        disp(['ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),' : ',...
            num2str(dateIdx),' / ', num2str(size(MODISVI,3))]);
        for row  = 1:noCells
            for col = 1:noCells                
                
                tempVi = MODISVI(row,col,dateIdx);
                tempLst = tempLstAll(dateIdx, :);
                
                if isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                    
                    minTemp = VT(1,1) + VT(2,1)*tempVi;
                    maxTemp = VT(3,1) + VT(4,1)*tempVi;
                    
                    tempValue = (maxTemp - tempLst)/(maxTemp-minTemp);
                    
                    if tempValue > 1 tempValue = 1; end
                    if tempValue < 0 tempValue = 0; end
                    
                    vtci(row,col,dateIdx) = tempValue;
                    
                end
            end
        end
        toc
    end
    
elseif strcmp(VTYP,'_INT') == 1 % climate classification-derived TVDI
    
    for dateIdx = 1:size(MODISVI,3)
        tic
        disp(['ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),' : ',...
            num2str(dateIdx),' / ', num2str(size(MODISVI,3))]);
        for row  = 1:noCells
            for col = 1:noCells
                
                tempVi = MODISVI(row,col,dateIdx);
                tempLst = tempLstAll(dateIdx, :);
                
                if isnan(tempVi) ~= 1 && isnan(tempLst) ~= 1
                    
                    vi = tempVT(:,1); minLST = tempVT(:,2); maxLST = tempVT(:,3);
                    minTemp = interp1(vi,minLST,tempVi,'linear','extrap');
                    maxTemp = interp1(vi,maxLST,tempVi,'linear','extrap');
                    
                    tempValue = (maxTemp - tempLst)/(maxTemp-minTemp);                    
                    
                    if tempValue > 1 tempValue = 1; end
                    if tempValue < 0 tempValue = 0; end
                    
                    vtci(row,col,dateIdx) = tempValue;
                    
                end
            end
        end
        toc
    end
    
end

save_filename = [outputFolder,'/',...
    'ROW_',num2str(ROW_no),'_COL_',num2str(COL_no),'.mat'];
save(save_filename,'vtci','-v7.3');

end