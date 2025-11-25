% tbd, own implementation, only for 2D

function varargout = int_D_DP_ev_C_eu_u(spu, spv, spg, msh, C, u, dCdP)

    nParams = size(dCdP, 3);
    uel = zeros(size(spu.connectivity));
    dCdPel = zeros([size(spg.connectivity, 1), msh.ndim, size(dCdP, 3), msh.nel]);
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
        dCdPel(:, :, :, iel) = dCdP(spg.connectivity(:, iel), 1:msh.ndim, :);
    end

    %    1     2     3     4     5     6     7     8     9  
    % [ncomp ndim  mult   nqn    v     u     k     d    nel ]
    gradu = reshape (spu.shape_function_gradients, spu.ncomp, [], 1, msh.nqn, 1, spu.nsh_max, 1, 1, msh.nel);
    gradv = reshape (spv.shape_function_gradients, spv.ncomp, [], 1, msh.nqn, spv.nsh_max, 1, 1, 1, msh.nel);
    gradG = permute(spg.shape_function_gradients, [5,6,7,2,8,9,3,1,4]);

    jacdet = permute(msh.jacdet .* msh.quad_weights, [1,3,4,5,6,2]);

    gradu_u = sum(gradu.*permute(uel, [3,4,5,6,7,1,8,9,2]), 6);

    Bu_u = zeros(3, 2, 1, msh.nqn, 1, 1, 1, 1, msh.nel);
    Bu_u(1,1,:,:,:,:,:,:,:) = gradu_u(1,1,:,:,:,:,:,:,:);
    Bu_u(2,2,:,:,:,:,:,:,:) = gradu_u(2,2,:,:,:,:,:,:,:);
    Bu_u(3,1,:,:,:,:,:,:,:) = gradu_u(1,2,:,:,:,:,:,:,:);
    Bu_u(3,2,:,:,:,:,:,:,:) = gradu_u(2,1,:,:,:,:,:,:,:);

    Bv = zeros(3, 2, 1, msh.nqn, spu.nsh_max, 1, 1, 1, msh.nel);
    Bv(1,1,:,:,:,:,:,:,:) = gradv(1,1,:,:,:,:,:,:,:);
    Bv(2,2,:,:,:,:,:,:,:) = gradv(2,2,:,:,:,:,:,:,:);
    Bv(3,1,:,:,:,:,:,:,:) = gradv(1,2,:,:,:,:,:,:,:);
    Bv(3,2,:,:,:,:,:,:,:) = gradv(2,1,:,:,:,:,:,:,:);
    
    DkdGradNu_u = permute(gradu_u.*gradG, [1,8,3,4,5,6,7,2,9]);
    DkdGradNv = permute(gradv.*gradG, [1,8,3,4,5,6,7,2,9]);
    
    DkdBu_u = zeros(3, 2, 1, msh.nqn, 1, 1, spg.nsh_max, msh.ndim, msh.nel);
    DkdBu_u(1,1,:,:,:,:,:,:,:) = DkdGradNu_u(1,1,:,:,:,:,:,:,:);
    DkdBu_u(2,2,:,:,:,:,:,:,:) = DkdGradNu_u(2,2,:,:,:,:,:,:,:);
    DkdBu_u(3,1,:,:,:,:,:,:,:) = DkdGradNu_u(1,2,:,:,:,:,:,:,:);
    DkdBu_u(3,2,:,:,:,:,:,:,:) = DkdGradNu_u(2,1,:,:,:,:,:,:,:);

    DkdBv = zeros(3, 2, 1, msh.nqn, spu.nsh_max, 1, spg.nsh_max, msh.ndim, msh.nel);
    DkdBv(1,1,:,:,:,:,:,:,:) = DkdGradNv(1,1,:,:,:,:,:,:,:);
    DkdBv(2,2,:,:,:,:,:,:,:) = DkdGradNv(2,2,:,:,:,:,:,:,:);
    DkdBv(3,1,:,:,:,:,:,:,:) = DkdGradNv(1,2,:,:,:,:,:,:,:);
    DkdBv(3,2,:,:,:,:,:,:,:) = DkdGradNv(2,1,:,:,:,:,:,:,:);

    % first contribution
    BvCDkdBu_u = sum(permute(Bv, [2,3,1,4,5,6,7,8,9]).*sum(DkdBu_u.*permute(C, [2,3,1]), 1), 3);
    BvCDkdBu_u = reshape(sum(BvCDkdBu_u, [1,2]), msh.nqn, spv.nsh_max, 1, spg.nsh_max, msh.ndim, msh.nel);
    BvCDkdBu_u = sum(BvCDkdBu_u.*jacdet, 1);

    % second contribution
    DkdBvCBu_u = sum(permute(DkdBv, [2,3,1,4,5,6,7,8,9]).*sum(Bu_u.*permute(C, [2,3,1]), 1), 3);
    DkdBvCBu_u = reshape(sum(DkdBvCBu_u, [1,2]), msh.nqn, spv.nsh_max, 1, spg.nsh_max, msh.ndim, msh.nel);
    DkdBvCBu_u = sum(DkdBvCBu_u.*jacdet, 1);

    % third contribution
    BvCBu_uTrDkdJ = sum(permute(Bv, [2,3,1,4,5,6,7,8,9]).*sum(Bu_u.*permute(C, [2,3,1]), 1), 3).*gradG;
    BvCBu_uTrDkdJ = reshape(sum(BvCBu_uTrDkdJ, [1,2]), msh.nqn, spv.nsh_max, 1, spg.nsh_max, msh.ndim, msh.nel);
    BvCBu_uTrDkdJ = sum(BvCBu_uTrDkdJ.*jacdet, 1);

    dKdC = -BvCDkdBu_u - DkdBvCBu_u + BvCBu_uTrDkdJ;
    
    dKdP = sum(dKdC.*permute(dCdPel, [5,6,3,1,2,4]), [4,5]);
    values = permute(dKdP, [2,3,6,1,4,5]);

    ni = size(spv.connectivity, 1);
    np = nParams;
    nel = msh.nel;

    rows = repmat(permute(spv.connectivity, [1,3,2]), 1 , np, 1);
    cols = repmat(permute((1:nParams)',     [2,1,3]), ni, 1, nel);

    values = reshape(values, [], 1);
    
    rows = reshape(rows, [], 1);
    cols = reshape(cols, [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spu.ndof, nParams);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error ('int_D_DP_ev_C_eu_u: wrong number of output arguments')
    end
end
