function avgd_x = m_avg(x,wsize)

avgd_x = NaN*ones(size(x,1),1);
for i = 1:size(x,1)
    
    if i < wsize
        data = x(1:i,1);    
    elseif i >= wsize
        data = x(i-wsize+1:i,1);
    end
    
    avgd_x(i,1) = nanmean(data);

end

end

