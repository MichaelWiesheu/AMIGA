
function L2 = int_L2(spu, msh, u, u_ana)
    uel = zeros(size(spu.connectivity));
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
    end

     % ndim x nqn x 1 x nu x nel
    shpu = reshape(spu.shape_functions, spu.ncomp, msh.nqn, spu.nsh_max, msh.nel);
    u1 = sum(shpu.*permute(uel, [3,4,1,2]), 3);

    for idim = 1:msh.rdim
        x{idim} = reshape (msh.geo_map(idim,:,:), msh.nqn, msh.nel);
    end
    u2 = u_ana(x{:});  % [ncomp, nqn, nel]
    u2 = reshape (u2, spu.ncomp, msh.nqn, 1, msh.nel);

    jacdet = permute(msh.quad_weights.*msh.jacdet, [3,1,4,2]);

    L2 = sum((u1-u2).^2.*jacdet, [1,2,3,4]).^0.5;
end

