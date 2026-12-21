
function E = int_energy_mag(spu, msh, a, mat, args)
    arguments
        spu
        msh
        a 
        mat
        args.length = 1;        % axial length [m]
    end

    nt = size(a, 2);
    ael = zeros([size(spu.connectivity), nt]);
    for iel = 1:msh.nel
        ael(:, iel, :) = a(spu.connectivity(:, iel), :);
    end

    gradu = permute(spu.shape_function_gradients, [1,2,3,4]); % [dim, nquad, u, nel]
    Bx = sum(gradu(2,:,:,:).*permute(ael, [4,5,1,2,3]), 3);
    By = -sum(gradu(1,:,:,:).*permute(ael, [4,5,1,2,3]), 3);
    
    Bx = permute(Bx, [2,4,5,1,3]);
    By = permute(By, [2,4,5,1,3]);

    x = repmat(permute(msh.geo_map(1,:,:), [2,3,1]), [1,1,nt]);
    y = repmat(permute(msh.geo_map(2,:,:), [2,3,1]), [1,1,nt]);

    E_points = mat.getEnergyDensity(Bx, By, x, y);

    E = args.length*permute(sum(E_points.*msh.quad_weights.*msh.jacdet, [1,2]), [1,3,2]);
end

