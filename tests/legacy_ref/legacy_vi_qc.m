function qualChk = legacy_vi_qc(tempQC, noRows, noCols)
% VERBATIM QC decoding lines from legacy/USA_NEW/fun_prepare_VI.m.
    tempQC = dec2bin(tempQC,16);
    
    %     tempQC_All = tempQC(:,15:16); tempQC_All = bin2dec(tempQC_All);
    tempQC_VI = tempQC(:,11:14); tempQC_VI = bin2dec(tempQC_VI);
    
    qualChk = uint16(zeros(size(tempQC,1),1));
    qualChk(tempQC_VI <= 1) = 1; % good quality
    qualChk = reshape(qualChk, noRows, noCols);
end
