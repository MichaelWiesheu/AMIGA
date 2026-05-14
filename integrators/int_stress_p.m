% tbd, own implementation, only for 2D

function int_sig_mises_p = int_stress_p(spu, msh, C, u, sigma_max, p)

    uel = u(spu.connectivity);

    gradu = reshape (spu.shape_function_gradients, spu.ncomp, [], 1, msh.nqn, 1, spu.nsh_max, msh.nel);
    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,2]);

    Bu = zeros(3, 2, 1, msh.nqn, 1, spu.nsh_max, msh.nel);
    Bu(1,1,:,:,:,:,:,:,:) = gradu(1,1,:,:,:,:,:,:,:);
    Bu(2,2,:,:,:,:,:,:,:) = gradu(2,2,:,:,:,:,:,:,:);
    Bu(3,1,:,:,:,:,:,:,:) = gradu(1,2,:,:,:,:,:,:,:);
    Bu(3,2,:,:,:,:,:,:,:) = gradu(2,1,:,:,:,:,:,:,:);

    strain = sum(Bu .* permute(uel, [4,3,5,6,7,1,2]), [2,6]);

    stress = sum(strain.*permute(C, [2,1]), 1);
    stress = permute(stress, [2,4,1,7,3,5,6]); % 3 x nqn x 1 x nel
    sigxx = stress(1,:,:,:);
    sigyy = stress(2,:,:,:);
    sigxy = stress(3,:,:,:);

    sigma_mises = sqrt(sigxx.*sigxx + sigyy.*sigyy - sigxx.*sigyy + 3*sigxy.*sigxy + 1e-10); %  + regularization term
    sigma_mises_rel = sigma_mises ./ sigma_max;

    int_sig_mises_p = sum(sigma_mises_rel.^p .* jacdet, "all");
end
