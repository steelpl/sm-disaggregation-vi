function fun_toget_MED_VTCI_ClearDay(i,inputFolderLST, inputFolderVI,outputFolder,...
    non_completed,VT,lst_coarse,vi_coarse,vtci_coarse)

fileName = non_completed{i, 1};

formatSpec = '%s %d %s %s';
Details = textscan(fileName, formatSpec,'Delimiter', '_');
ROW_stn = Details{1, 2};
COL_stn = char(Details{1,4});
formatSpec = '%d %s';
COL_stn = textscan(COL_stn, formatSpec,'Delimiter', '.');
COL_stn = COL_stn{1, 1};

filePath = [inputFolderLST,'/',non_completed{i, 1}];
file_exist_input = exist(filePath, 'file');
if file_exist_input ~= 2
    return
end

lst_coarse_stn = lst_coarse(ROW_stn, COL_stn,:);
lst_coarse_stn = lst_coarse_stn(:);

vi_coarse_stn = vi_coarse(ROW_stn,COL_stn,:); 
vi_coarse_stn = vi_coarse_stn(:);

vtci_coarse_stn = vtci_coarse(ROW_stn,COL_stn,:); 
vtci_coarse_stn = vtci_coarse_stn(:);

load(filePath);  var_name = whos('-file',filePath);
var_name = var_name.name; eval(['LST = ',var_name,';']); eval(['clear ',var_name,';']);

filePath = [inputFolderVI,'/',non_completed{i, 1}];
file_exist_input = exist(filePath, 'file');

if file_exist_input ~= 2
    return
end

load(filePath);  var_name = whos('-file',filePath);
var_name = var_name.name; eval(['vi_fine = ',var_name,';']); eval(['clear ',var_name,';']);

% VTCI feature space defined by coarse LST and NDVI
Linear_coeff = VT(ROW_stn,COL_stn,:); Linear_coeff = Linear_coeff(:);
if sum(~isnan(Linear_coeff)) < 4
    return
end

a_min  = Linear_coeff(1,1); % Intercept
b_min = Linear_coeff(2,1); % Slope
a_max  = Linear_coeff(3,1); % Intercept
b_max = Linear_coeff(4,1); % Slope

% vi_dummy = 0:0.1:1;
% minLST_hat = a_min+b_min*vi_dummy;
% maxLST_hat = a_max+b_max*vi_dummy;
% 
% plot(vi_dummy, minLST_hat, 'b-'); % wet edge
% hold on
% plot(vi_dummy, maxLST_hat, 'r-'); % dry edge
% xlim([0,1]); ylim([200,320]);

% Calculating fine scale VTCI
vtci = single(NaN*ones(size(LST)));
for dateIdx = 1:size(LST,3)
    tic
    disp([num2str(dateIdx),' / ', num2str(size(LST,3))]);
    
    tempVI_fine = vi_fine(:,:,dateIdx);    
    noObs = sum(~isnan(tempVI_fine(:)));
    tempVI_fine = (noObs*vi_coarse_stn(dateIdx,1)/nansum(tempVI_fine(:))).*tempVI_fine;        
    
    tempLST_fine = LST(:,:,dateIdx);    
    noObs = sum(~isnan(tempLST_fine(:)));
    tempLST_fine = (noObs*lst_coarse_stn(dateIdx,1)/nansum(tempLST_fine(:))).*tempLST_fine;    
    
    noData_Rate = sum(~isnan(tempLST_fine(:)));
    noData_Rate = noData_Rate/625;
    
    tempvtci = single(NaN*ones(25,25));    
    if noData_Rate>= 0
        
        for row  = 1:25
            for col = 1:25
                
                tempVI_IJ = tempVI_fine(row,col);
                tempLST_IJ = tempLST_fine(row,col);
                
                %             plot(tempVI_IJ, tempLST_IJ,'k+');
                %             hold off
                
                if isnan(tempVI_IJ) ~= 1 && isnan(tempLST_IJ) ~= 1
                    
                    minTemp = a_min + b_min*tempVI_IJ;
                    maxTemp = a_max + b_max*tempVI_IJ;
                    
                    tempValue = (maxTemp - tempLST_IJ)/(maxTemp - minTemp);
                    
                    tempvtci(row,col) = tempValue;
                    
                end
            end
        end
        
    end
    
    tempvtci(tempvtci>1) = NaN; tempvtci(tempvtci<0) = NaN;    
    
    vtci(:,:,dateIdx) = tempvtci;    
    toc
    
%     imagesc(tempvtci)
%     LST_today = LST(:,:,dateIdx); LST_today = LST_today(:);
%     title(['LST = ',num2str(nanmean(LST_today))])
    
end

% vtci(vtci>1) = 1; vtci(vtci<0) = 0;
save_filename = [outputFolder,'/',...
    'ROW_',num2str(ROW_stn),'_COL_',num2str(COL_stn),'.mat'];
save(save_filename,'vtci','-v7.3');

end