% tbd, own implementation, only for 2D

function int_sig_mises_p_dx = int_D_DP_stress_p(spu, spg, msh, C, u, sigma_max, p, dCdP)
    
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
    gradG = permute(spg.shape_function_gradients, [5,6,7,2,8,9,3,1,4]);

    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,2]);

    gradu_u = sum(gradu.*permute(uel, [3,4,5,6,7,1,8,9,2]), 6);

    Bu_u = zeros(3, 2, 1, msh.nqn, 1, 1, 1, 1, msh.nel);
    Bu_u(1,1,:,:,:,:,:,:,:) = gradu_u(1,1,:,:,:,:,:,:,:);
    Bu_u(2,2,:,:,:,:,:,:,:) = gradu_u(2,2,:,:,:,:,:,:,:);
    Bu_u(3,1,:,:,:,:,:,:,:) = gradu_u(1,2,:,:,:,:,:,:,:);
    Bu_u(3,2,:,:,:,:,:,:,:) = gradu_u(2,1,:,:,:,:,:,:,:);
    
    DkdGradNu_u = permute(gradu_u.*gradG, [1,8,3,4,5,6,7,2,9]);
    
    DkdBu_u = zeros(3, 2, 1, msh.nqn, 1, 1, spg.nsh_max, msh.ndim, msh.nel);
    DkdBu_u(1,1,:,:,:,:,:,:,:) = DkdGradNu_u(1,1,:,:,:,:,:,:,:);
    DkdBu_u(2,2,:,:,:,:,:,:,:) = DkdGradNu_u(2,2,:,:,:,:,:,:,:);
    DkdBu_u(3,1,:,:,:,:,:,:,:) = DkdGradNu_u(1,2,:,:,:,:,:,:,:);
    DkdBu_u(3,2,:,:,:,:,:,:,:) = DkdGradNu_u(2,1,:,:,:,:,:,:,:);

    dstress_dCkd = -sum(DkdBu_u.*permute(C, [2,3,1]), [1,2]);
    dstress_dP = permute(sum(dstress_dCkd.*permute(dCdPel, [3,5,6,7,8,9,1,2,4]), [7,8]), [3,4,1,9,2,5,6,7,8]);
    d_sigxx_dP = dstress_dP(1,:,:,:);
    d_sigyy_dP = dstress_dP(2,:,:,:);
    d_sigxy_dP = dstress_dP(3,:,:,:);


    stress =  sum(Bu_u.*permute(C, [2,3,1]), [1,2]);
    stress = permute(stress, [3,4,1,9,2,5,6,7,8]);
    sigxx = stress(1,:,:,:);
    sigyy = stress(2,:,:,:);
    sigxy = stress(3,:,:,:);

    sigma_mises = sqrt(sigxx.*sigxx+sigyy.*sigyy-sigxx.*sigyy+3*sigxy.*sigxy + 1e-10); %  + regularization term
    sigma_mises_rel = sigma_mises ./ sigma_max;

    dint_dsigma_mises = 0.5.*p./sigma_max.*sigma_mises_rel.^(p-1)./sigma_mises;

    dsig_mises_p_dP_1 = dint_dsigma_mises.*(2*sigxx.*d_sigxx_dP + 2*sigyy.*d_sigyy_dP ...
        - sigxx.*d_sigyy_dP - sigyy.*d_sigxx_dP  + 6*sigxy.*d_sigxy_dP);
    dsig_mises_p_dP_1 = reshape(sum(dsig_mises_p_dP_1.* jacdet, [2,4]), 1, []);

    gradG_P = sum(permute(gradG, [7,4,8,9,1,2,3,5,6]).*permute(dCdPel, [1,5,2,4,3]), [1,3]);
    dsig_mises_p_dP_2 = reshape(sum((sigma_mises./sigma_max).^p.*gradG_P.*jacdet, [2,4]), 1, []);

    
    int_sig_mises_p_dx = dsig_mises_p_dP_1 + dsig_mises_p_dP_2;

end
