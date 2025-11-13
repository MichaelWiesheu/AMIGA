
function zdKdP = int_D_DP_gradu_u_gradv_v(spu, spv, spg, msh, u, v, dCdP)
    nParams = size(dCdP, 3);
    uel = zeros(size(spu.connectivity));
    vel = zeros(size(spu.connectivity));
    dCdPel = zeros([size(spg.connectivity, 1), msh.ndim, nParams, msh.nel]);
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
        vel(:, iel) = v(spu.connectivity(:, iel));
        dCdPel(:, :, :, iel) = dCdP(spg.connectivity(:, iel), 1:msh.ndim, :);
    end

    gradG = permute(spg.shape_function_gradients, [1,2,5,6,3,4]);
    gradv = permute(spv.shape_function_gradients, [1,2,3,5,6,4]);
    gradu = permute(spu.shape_function_gradients, [1,2,5,3,6,4]);

    gradv_v = sum(gradv.*permute(vel, [3,4,1,5,6,2]), 3);
    gradu_u = sum(gradu.* permute(uel, [3,4,5,1,6,2]), 4);

    jacdet = permute(msh.jacdet, [3,1,4,5,6,2]);
    weights = permute(msh.quad_weights, [3,1,4,5,6,2]);

    dK1dC = -weights.*jacdet.*sum(gradG.*gradv_v, 1).*gradu_u;
    dK2dC = -weights.*jacdet.*sum(gradG.*gradu_u, 1).*gradv_v;
    dK3dC = weights.*jacdet.*gradG.*sum(gradu_u.*gradv_v, 1);

    zdKdC = sum(dK1dC + dK2dC + dK3dC, 2);

    zdKdP = squeeze(sum(zdKdC.* permute(dCdPel, [2,3,5,6,1,4]), [1,5,6]));
end
