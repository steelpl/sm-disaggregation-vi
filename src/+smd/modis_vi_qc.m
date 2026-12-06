function good = modis_vi_qc(qa)
%MODIS_VI_QC Good-quality mask from the MOD13 'VI Quality' layer.
%   good = smd.modis_vi_qc(qa) is true where the VI usefulness index (bits 2-5)
%   is 0 or 1, i.e. the legacy test bin2dec(dec2bin(qa,16)(:,11:14)) <= 1, but
%   computed with bit operations (no string conversion).

if isa(qa, 'int16')
    qa = reshape(typecast(qa(:), 'uint16'), size(qa));
end
qa = uint16(qa);
good = bitand(bitshift(qa, -2), uint16(15)) <= 1;
end
