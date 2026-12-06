function fun_prepare_VI(RES, VI,stnIdx,startDate,yyyyDoy_all,...
    scc,allInform,dateNumsVI,...
    inputVI, outputFolder)

cellSizeCoarse = 0.25; % in degree
if strcmp(RES,'COA') == 1
    noRows = 5; noCols = 5; % for 'COA'
    cellSizeTobe = 0.25; % in degree
    
elseif strcmp(RES,'MED') == 1
    noRows = 25; noCols = 25; % for 'MED'
    cellSizeTobe = 0.05; % in degree
    
elseif strcmp(RES,'FINE') == 1
    noRows = 125; noCols = 125; % for 'FINE'
    cellSizeTobe = 0.01; % in degree
    
end
cellSizeRatio =cellSizeCoarse/cellSizeTobe;
noCells = round(cellSizeRatio);

row_local_coa = scc(stnIdx,1);
col_local_coa = scc(stnIdx,2);

name_stn = allInform{row_local_coa == cell2mat(allInform(:,7)) &...
    col_local_coa == cell2mat(allInform(:,8)),2};

disp([name_stn, ' Starts']);

load('OBSTIME_COA_daily.mat')

dateNumsSM = obstime_crop(row_local_coa,col_local_coa,:);
dateNumsSM = dateNumsSM(:);

if isnan(dateNumsSM(1,1)) == 1
    dateNumsSM(1,1) = datenum(num2str(startDate),'yyyymmdd');
    
end

nanx = isnan(dateNumsSM);
t = 1:numel(dateNumsSM);
dateNumsSM(nanx) = interp1(t(~nanx), dateNumsSM(~nanx), t(nanx));

if isnan(dateNumsSM(end,1)) == 1
    dateNumsSM(end,1) = dateNumsSM(end-1,1) + 1;
    
end

row_start = (row_local_coa - 3)*noCells+1; row_end = (row_local_coa + 2)*noCells;
col_start = (col_local_coa - 3)*noCells+1; col_end = (col_local_coa + 2)*noCells;
k = 1;
vi_16day = single(NaN(noRows,noCols,size(yyyyDoy_all,1)));
%     WM_16day = single(NaN(noRows,noCols,size(yyyyDoy_all,1))); % water marks: ndvi < 0
for i = 1:size(yyyyDoy_all,1)
    
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*','Quality','*.tif']);
    tempQC = geotiffread([inputVI,'/',files(1).name]);
    tempQC = tempQC(row_start:row_end,col_start:col_end);
    
    tempQC = dec2bin(tempQC,16);
    
    %     tempQC_All = tempQC(:,15:16); tempQC_All = bin2dec(tempQC_All);
    tempQC_VI = tempQC(:,11:14); tempQC_VI = bin2dec(tempQC_VI);
    
    qualChk = uint16(zeros(size(tempQC,1),1));
    qualChk(tempQC_VI <= 1) = 1; % good quality
    qualChk = reshape(qualChk, noRows, noCols);
    
    files = dir([inputVI,'/*',num2str(yyyyDoy_all(i,1)),'*',VI,'*.tif']);
    tempvi = geotiffread([inputVI,'/',files(1).name]);
    tempvi = tempvi(row_start:row_end,col_start:col_end);
    %     tempWM = zeros(size(tempvi));
    
    tempvi = single(tempvi);tempvi(tempvi==-3000 | qualChk ~=1) = NaN; tempvi = tempvi*0.0001;
    %     tempWM(tempvi<0) = 1;
    tempvi(tempvi<0) = NaN;
    %     try
    %         [tempvi,~,~] = deleteoutliers(tempvi(:),0.05,1); % To remove outliers which is out of 95% confidence level
    %         tempvi = reshape(tempvi,noCells*3,noCells*3,[]);
    %     catch
    %     end
    %
    %     try
    %         tempvi = knnimpute(tempvi);
    %     catch
    %     end
    
    %     imagesc(tempvi); colorbar
    vi_16day(:,:,k) = single(tempvi);
    %         WM_16day(:,:,k) = single(tempWM);
    
    k = k+1;
    
end

disp([name_stn,' - QC completed'])

warning('off','all')
vi_16day_smoothn = smoothn(vi_16day,10^-6, 'robust');

% for row  = 1:noRows    
%     for col = 1:noCols
%         v = vi_16day_smoothn(row, col,:); v = v(:); v = double(v);
%         v = sgolayfilt(v,6,9);
%         vi_16day_smoothn(row, col,:) = v;
%         
%     end   
% end
% 
for i = 1:size(vi_16day_smoothn,3)
    tempVI = vi_16day_smoothn(:,:,i);
    
    %         subplot(1,2,1)
    %         imagesc(tempVI); colorbar
    %
    %         subplot(1,2,2)
    tempVI = imguidedfilter(tempVI);
    %         imagesc(tempVI); colorbar
    
    vi_16day_smoothn(:,:,i) = tempVI;
    
end

%     vi_16day_smoothn(WM_16day == 1) = NaN;

disp([name_stn,' - Smoothing completed'])

% Linearly interpolating 16-day VI into daily VI
x = dateNumsVI;
xq = dateNumsSM;
vi_daily = single(NaN(noRows,noCols,size(xq,1))); % interpolated vi
for row  = 1:noRows
    for col = 1:noCols
        v = vi_16day_smoothn(row, col,:); v = v(:);
        tempValue =  interp1(x,v,xq,'linear','extrap');
        %         disp(num2str(sum(~isnan(tempValue))))
        %         noData = [noData;sum(~isnan(tempValue))];
        vi_daily(row, col,:) = tempValue;
    end
end

disp([name_stn,' - Temporal interpolation completed'])

vi_daily = vi_daily(2*noCells+1:end-2*noCells,2*noCells+1:end-2*noCells,:);

save_filename = [outputFolder,'/',...
    'ROW_',num2str(row_local_coa),'_COL_',num2str(col_local_coa),'.mat'];
save(save_filename,'vi_daily','-v7.3');

end