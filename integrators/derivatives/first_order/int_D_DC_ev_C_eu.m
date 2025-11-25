% tbd, own implementation, only for 2D

function varargout = int_D_DC_ev_C_eu(spu, spv, spg, msh, C)
    
    %    1     2     3     4     5     6     7     8     9  
    % [ncomp ndim  mult   nqn    v     u     k     d    nel ]
    gradu = reshape (spu.shape_function_gradients, spu.ncomp, [], 1, msh.nqn, 1, spu.nsh_max, 1, 1, msh.nel);
    gradv = reshape (spv.shape_function_gradients, spv.ncomp, [], 1, msh.nqn, spv.nsh_max, 1, 1, 1, msh.nel);
    gradG = permute(spg.shape_function_gradients, [5,6,7,2,8,9,3,1,4]);

    jacdet = permute(msh.jacdet .* msh.quad_weights, [1,3,4,5,6,2]);

    Bu = zeros(3, 2, 1, msh.nqn, 1, spu.nsh_max, 1, 1, msh.nel);
    Bu(1,1,:,:,:,:,:,:,:) = gradu(1,1,:,:,:,:,:,:,:);
    Bu(2,2,:,:,:,:,:,:,:) = gradu(2,2,:,:,:,:,:,:,:);
    Bu(3,1,:,:,:,:,:,:,:) = gradu(1,2,:,:,:,:,:,:,:);
    Bu(3,2,:,:,:,:,:,:,:) = gradu(2,1,:,:,:,:,:,:,:);

    Bv = zeros(3, 2, 1, msh.nqn, spu.nsh_max, 1, 1, 1, msh.nel);
    Bv(1,1,:,:,:,:,:,:,:) = gradv(1,1,:,:,:,:,:,:,:);
    Bv(2,2,:,:,:,:,:,:,:) = gradv(2,2,:,:,:,:,:,:,:);
    Bv(3,1,:,:,:,:,:,:,:) = gradv(1,2,:,:,:,:,:,:,:);
    Bv(3,2,:,:,:,:,:,:,:) = gradv(2,1,:,:,:,:,:,:,:);
    
    DkdGradNu = permute(gradu.*gradG, [1,8,3,4,5,6,7,2,9]);
    DkdGradNv = permute(gradv.*gradG, [1,8,3,4,5,6,7,2,9]);
    
    DkdBu = zeros(3, 2, 1, msh.nqn, 1, spu.nsh_max, spg.nsh_max, msh.ndim, msh.nel);
    DkdBu(1,1,:,:,:,:,:,:,:) = DkdGradNu(1,1,:,:,:,:,:,:,:);
    DkdBu(2,2,:,:,:,:,:,:,:) = DkdGradNu(2,2,:,:,:,:,:,:,:);
    DkdBu(3,1,:,:,:,:,:,:,:) = DkdGradNu(1,2,:,:,:,:,:,:,:);
    DkdBu(3,2,:,:,:,:,:,:,:) = DkdGradNu(2,1,:,:,:,:,:,:,:);

    DkdBv = zeros(3, 2, 1, msh.nqn, spu.nsh_max, 1, spg.nsh_max, msh.ndim, msh.nel);
    DkdBv(1,1,:,:,:,:,:,:,:) = DkdGradNv(1,1,:,:,:,:,:,:,:);
    DkdBv(2,2,:,:,:,:,:,:,:) = DkdGradNv(2,2,:,:,:,:,:,:,:);
    DkdBv(3,1,:,:,:,:,:,:,:) = DkdGradNv(1,2,:,:,:,:,:,:,:);
    DkdBv(3,2,:,:,:,:,:,:,:) = DkdGradNv(2,1,:,:,:,:,:,:,:);

    % first contribution
    BvCDkdBu = sum(permute(Bv, [2,3,1,4,5,6,7,8,9]).*sum(DkdBu.*permute(C, [2,3,1]), 1), 3);
    BvCDkdBu = reshape(sum(BvCDkdBu, [1,2]), msh.nqn, spv.nsh_max, spu.nsh_max, spg.nsh_max, msh.ndim, msh.nel);
    BvCDkdBu = sum(BvCDkdBu.*jacdet, 1);

    % second contribution
    DkdBvCBu = sum(permute(DkdBv, [2,3,1,4,5,6,7,8,9]).*sum(Bu.*permute(C, [2,3,1]), 1), 3);
    DkdBvCBu = reshape(sum(DkdBvCBu, [1,2]), msh.nqn, spv.nsh_max, spu.nsh_max, spg.nsh_max, msh.ndim, msh.nel);
    DkdBvCBu = sum(DkdBvCBu.*jacdet, 1);

    % third contribution
    BvCBuTrDkdJ = sum(permute(Bv, [2,3,1,4,5,6,7,8,9]).*sum(Bu.*permute(C, [2,3,1]), 1), 3).*gradG;
    BvCBuTrDkdJ = reshape(sum(BvCBuTrDkdJ, [1,2]), msh.nqn, spv.nsh_max, spu.nsh_max, spg.nsh_max, msh.ndim, msh.nel);
    BvCBuTrDkdJ = sum(BvCBuTrDkdJ.*jacdet, 1);

    values = -BvCDkdBu - DkdBvCBu + BvCBuTrDkdJ;
    % values = BvCBuTrDkdJ;
    values = permute(values, [2,3,4,5,6,1]);

    ni = size(spv.connectivity, 1);
    nj = size(spu.connectivity, 1);
    nk = size(spg.connectivity, 1);
    nd = msh.ndim;
    nel = msh.nel;

    dimi = repmat(permute(spv.connectivity, [1,3,4,5,2]), 1 , nj, nk, nd, 1);
    dimj = repmat(permute(spu.connectivity, [3,1,4,5,2]), ni, 1 , nk, nd, 1);
    dimk = repmat(permute(spg.connectivity, [3,4,1,5,2]), ni, nj, 1 , nd, 1);
    dimd = repmat(permute((1:msh.ndim)',    [2,3,4,1]),   ni, nj, nk, 1 , nel);

    values = reshape(values, [], 1);
    
    dimi = reshape(dimi, [], 1);
    dimj = reshape(dimj, [], 1);
    dimk = reshape(dimk, [], 1);
    dimd = reshape(dimd, [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sptensor ([dimi, dimj, dimk, dimd], values, [spv.ndof, spu.ndof, spg.ndof, msh.ndim]);
    elseif (nargout == 2)
        varargout{1} = [dimi, dimj, dimk, dimd];
        varargout{2} = values;
    else
        error ('int_D_DC_ev_C_eu: wrong number of output arguments')
    end
end
