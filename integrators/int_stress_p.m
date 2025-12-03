% tbd, own implementation, only for 2D

function int_sig_mises_p = int_stress_p(spu, msh, C, u, sigma_max, p)
    uel = zeros(size(spu.connectivity));
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
    end

    gradu = reshape (spu.shape_function_gradients, spu.ncomp, [], 1, msh.nqn, 1, spu.nsh_max, msh.nel);
    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,2]);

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

    sigma_mises = sqrt(sigxx.*sigxx+sigyy.*sigyy-sigxx.*sigyy+3*sigxy.*sigxy + 1e-10); % + regularization term
    sigma_mises_rel =  sigma_mises / sigma_max;

    int_sig_mises_p = sum(sigma_mises_rel.^p .* jacdet, "all");
end
