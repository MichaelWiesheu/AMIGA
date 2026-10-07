
function varargout = int_D_DP_omega2_r(spv, spg, msh, omega, rho, dCdP)
    nParams = size(dCdP, 3);
    dCdPel = zeros([size(spg.connectivity, 1), msh.ndim, nParams, msh.nel]);
    for iel = 1:msh.nel
        dCdPel(:, :, :, iel) = dCdP(spg.connectivity(:, iel), 1:msh.ndim, :);
    end

    % ncomp x nqn x nsh_u x nsh_G x nel
    shpv = permute(spv.shape_functions, [1,2,3,5,6,4]); 
    gradG = permute(spg.shape_function_gradients, [5,2,6,3,1,4]);
    G = permute(spg.shape_functions, [4,1,5,2,6,3]); % same as parametric ones
    x = permute(msh.geo_map, [1,2,4,5,6,3]);

    jacdet = permute(msh.jacdet.*msh.quad_weights, [3,1,4,5,6,2]);
    % f = rho*omega^2*[x;y]
    % d/dc [x;y].v   jdet
    df1dC = zeros(spv.ncomp, msh.nqn, spv.nsh_max, spg.nsh_max, msh.ndim, msh.nel);
    df1dC(1,:,:,:,1,:) = rho.*omega.^2.*jacdet.*G.*shpv(1,:,:,:,:,:,:);
    df1dC(2,:,:,:,2,:) = rho.*omega.^2.*jacdet.*G.*shpv(2,:,:,:,:,:,:);

    % [x;y].v   d/dc jdet
    df2dC = rho.*omega.^2.*jacdet.*shpv.*x.*gradG;

    dfdC = permute(sum(df1dC + df2dC, 2), [2,1,3,4,5,6]);

    dfdP = sum(dfdC .* permute(dCdPel, [3,5,6,1,2,4]), [4,5]);
    dfdP = permute(dfdP, [1,3,6,2,4,5]);

    rows = repmat(permute(spv.connectivity, [4,1,2,3]), nParams, 1, 1, 1);
    cols = repmat((1:nParams)', spv.nsh_max, msh.nel, spv.ncomp);

    dfdP = reshape(dfdP, [], 1);
    rows = reshape(rows, [], 1);
    cols = reshape(cols, [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, dfdP, spv.ndof, nParams);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = dfdP;
    else
        error ('int_D_DP_omega2_r: wrong number of output arguments')
    end
end
