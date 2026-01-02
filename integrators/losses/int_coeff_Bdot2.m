% losses for laminated material

function Losses = int_coeff_Bdot2(spu, msh, AzPrime, coeff, args)
    arguments
        spu
        msh
        AzPrime 
        coeff
        args.length = 1;        % axial length [m]
    end

    % Ndof x Nel x nT
    AzPrime_el = zeros([size(spu.connectivity), size(AzPrime, 2)]);
    for iel = 1:msh.nel
        AzPrime_el(:, iel, :) = AzPrime(spu.connectivity(:, iel), :);
    end
    
    gradu = permute(spu.shape_function_gradients, [1,2,3,5,4]); % [dim, nquad, u, t, nel]
    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,5,2]);
    gradNi_adoti = sum(gradu.*permute(AzPrime_el, [4,5,1,3,2]), 3);
    
    Bdot2 = sum(gradNi_adoti.^2, 1);

    Losses = args.length*coeff*sum(jacdet.*Bdot2, [2,5]);
    Losses = permute(Losses, [3,4,2,1]);
end
