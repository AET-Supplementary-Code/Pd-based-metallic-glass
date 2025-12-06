function [atomtype] =get_atomtype_CCmethod_vol_useInd(DataMatrix, atom_pos, avatom_group1, avatom_group2, avatomNA, boxhalfsize, useInd)

atomtype = zeros(1,size(atom_pos,2));

for kkk=1:size(atom_pos,2)
    curr_x = round(atom_pos(1,kkk));
    curr_y = round(atom_pos(2,kkk));
    curr_z = round(atom_pos(3,kkk));
    
    curr_vol = DataMatrix(curr_x-boxhalfsize:curr_x+boxhalfsize,...
                          curr_y-boxhalfsize:curr_y+boxhalfsize,...
                          curr_z-boxhalfsize:curr_z+boxhalfsize);
    
    D_group1 = sum(abs(curr_vol(useInd)-avatom_group1(useInd)));   % Rfactor N=1  ; all elements > 0 
    D_group2 = sum(abs(curr_vol(useInd)-avatom_group2(useInd)));
    D_NA = sum(abs(curr_vol(useInd)-avatomNA(useInd)));
    
%     D_group1 = sum(abs(curr_vol(useInd)-avatom_group1(useInd)))./(sum(avatom_group1(useInd))).^(1/3);   % Rfactor N=1  ; all elements > 0 
%     D_group2 = sum(abs(curr_vol(useInd)-avatom_group2(useInd)))./(sum(avatom_group2(useInd))).^(1/3);
%     D_NA = sum(abs(curr_vol(useInd)-avatomNA(useInd)))./(sum(avatomNA(useInd))).^(1/3);
    
    D_ar = [D_group1; D_group2; D_NA];
    
    [Min, MinInd] = min(D_ar);
    
    if MinInd == 1
        atomtype(kkk) = 1;
    elseif MinInd == 2
        atomtype(kkk) = 2;
    elseif MinInd == 3
        atomtype(kkk) = -1;
    end
end
   
fprintf('Candidate atoms: %d; nonatoms: %d\n', nnz(atomtype > 0), nnz(atomtype == -1));
