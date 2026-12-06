function vi_daily = legacy_vi_to_daily(vi_16day, dateNumsVI, dateNumsSM, noCells)
% Body = VERBATIM lines 98-144 of legacy/USA_NEW/fun_prepare_VI.m (disp lines removed).
name_stn = 'test'; %#ok<NASGU>
noRows = size(vi_16day,1); noCols = size(vi_16day,2);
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


vi_daily = vi_daily(2*noCells+1:end-2*noCells,2*noCells+1:end-2*noCells,:);
end
