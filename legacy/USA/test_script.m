load('LPRM_lst_DSC.mat')
lst1 = LPRM_lst;

load('LPRM_lst_DSC_full.mat')
lst2 = lst;

for i = 1:1248
    
    subplot(1,2,1)
    imagesc(lst1(:,:,i))
    title('normal LST')
    
    subplot(1,2,2)
    imagesc(lst2(:,:,i))
    title('full LST')
    
end