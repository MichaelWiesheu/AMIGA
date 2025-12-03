% tbd, own implementation, only for 2D

function int_sig_mises_p_du = int_d_du_stress_p(spu, msh, C, u, sigma_max, p)
    uel = zeros(size(spu.connectivity));
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
    end

    gradu = reshape (spu.shape_function_gradients, spu.ncomp, [], 1, msh.nqn, 1, spu.nsh_max, msh.nel);
    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,2]);

    Bu = zeros(3, 2, 1, msh.nqn, 1, spu.nsh_max, msh.nel);
    Bu(1,1,:,:,:,:,:,:,:) = gradu(1,1,:,:,:,:,:,:,:);
    Bu(2,2,:,:,:,:,:,:,:) = gradu(2,2,:,:,:,:,:,:,:);
    Bu(3,1,:,:,:,:,:,:,:) = gradu(1,2,:,:,:,:,:,:,:);
    Bu(3,2,:,:,:,:,:,:,:) = gradu(2,1,:,:,:,:,:,:,:);

    gradu_u = sum(gradu.*permute(uel, [3,4,5,6,7,1,2]), 6);

    Bu_u = zeros(3, 2, 1, msh.nqn, 1, 1, msh.nel);
    Bu_u(1,1,:,:,:,:,:) = gradu_u(1,1,:,:,:,:,:);
    Bu_u(2,2,:,:,:,:,:) = gradu_u(2,2,:,:,:,:,:);
    Bu_u(3,1,:,:,:,:,:) = gradu_u(1,2,:,:,:,:,:);
    Bu_u(3,2,:,:,:,:,:) = gradu_u(2,1,:,:,:,:,:);
    
    stress =  sum(Bu_u.*permute(C, [2,3,1]), [1,2]);
    stress = permute(stress, [3,4,1,7,2,5,6]);
    sigxx = stress(1,:,:,:);
    sigyy = stress(2,:,:,:);
    sigxy = stress(3,:,:,:);

    sigma_mises = sqrt(sigxx.*sigxx+sigyy.*sigyy-sigxx.*sigyy+3*sigxy.*sigxy + 1e-10); %  + regularization term
    sigma_mises_rel = sigma_mises ./ sigma_max;

    dint_dsigma_mises = 0.5.*p./sigma_max.*sigma_mises_rel.^(p-1)./sigma_mises;

    dSigma_du = sum(Bu.*permute(C, [2,3,1]), [1,2]);
    dSigma_du = permute(dSigma_du, [3,4,6,7,1,2,5]);
    dSigmaxx_du = dSigma_du(1,:,:,:);
    dSigmayy_du = dSigma_du(2,:,:,:);
    dSigmaxy_du = dSigma_du(3,:,:,:);

    dsig_mises_p_du = dint_dsigma_mises.*(2*sigxx.*dSigmaxx_du + 2*sigyy.*dSigmayy_du ...
        - sigxx.*dSigmayy_du - sigyy.*dSigmaxx_du  + 6*sigxy.*dSigmaxy_du);
    
    values = permute(sum(dsig_mises_p_du.* jacdet, 2), [3,4,1,2]);

    rows = spu.connectivity;
    cols = ones(size(rows));

    rows = reshape(rows, [], 1);
    cols = reshape(cols, [], 1);
    values = reshape(values, [], 1);
   
    int_sig_mises_p_du = full(sparse(rows, cols, values, spu.ndof, 1));
end
