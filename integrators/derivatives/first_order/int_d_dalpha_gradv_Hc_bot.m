
function varargout = int_d_dalpha_gradv_Hc_bot(spv, msh, material)

    gradv = spv.shape_function_gradients;

    alpha = material.MagnetizationDirection(msh.geo_map(1,:,:), msh.geo_map(2,:,:));
    H_parallel = material.Coercivity;
    H_perpendicular = 0;

    dHx_alpha =  -sin(alpha).*H_parallel - cos(alpha).*H_perpendicular;
    dHy_alpha =  cos(alpha).*H_parallel - sin(alpha).*H_perpendicular;

    H_bot = cat(1, -dHy_alpha, dHx_alpha);
    H_bot = permute(H_bot, [1,2,4,3]);

    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,2]);

    values = reshape(sum(jacdet.*sum(gradv.*H_bot, 1), 2), [], 1);

    rows = reshape(spv.connectivity, [], 1);
    cols = ones(size(rows));

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, 1);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('int_d_dalpha_gradv_Hc_bot: wrong number of output arguments')
    end
end