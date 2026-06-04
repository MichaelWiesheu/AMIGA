% losses for massive material

function Losses = int_sigma_E2(spu, msh, AzPrime, sigma, args)
    arguments
        spu
        msh
        AzPrime 
        sigma
        args.length = 1;        % axial length [m]^
        args.deltaPhi = 0;      % optional for E = sigma(-Az_dot - deltaPhi)^2
    end

    % Ndof x Nel x nT
    AzPrime_el = zeros([size(spu.connectivity), size(AzPrime, 2)]);
    for iel = 1:msh.nel
        AzPrime_el(:, iel, :) = AzPrime(spu.connectivity(:, iel), :);
    end

    shpu = permute(spu.shape_functions, [1,2,4,3]); % [nquad, u, t, nel]
    jacdet = permute(msh.jacdet .* msh.quad_weights, [1,3,4,2]);

    E = -sum(permute(AzPrime_el, [4,1,3,2]).*shpu, 2) - args.deltaPhi;

    Losses = args.length*sigma*sum(jacdet.*E.^2, [1,4]);
    Losses = permute(Losses, [2,3,1]);
end
