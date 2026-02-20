
function varargout = int_gradv_H_bot1(spu, spv, msh, a, material)
    ael = zeros(size(spu.connectivity));
    for iel = 1:msh.nel
        ael(:, iel) = a(spu.connectivity(:, iel));
    end

    % gradu = permute(spu.shape_function_gradients, [1,2,5,3,4]);
    gradv = spv.shape_function_gradients;

    % gradNi_ai = sum(gradu.*permute(ael, [3,4,5,1,2]), 4);
    % Bx = permute(gradNi_ai(2,:,:,:,:), [1,2,5,3,4]);
    % By = -permute(gradNi_ai(1,:,:,:,:), [1,2,5,3,4]);
    
    % alpha = material.Angle(msh.geo_map(1,:,:), msh.geo_map(2,:,:));
    alpha = material.MagnetizationDirection(msh.geo_map(1,:,:), msh.geo_map(2,:,:));
    
    % B_parallel = cos(alpha).*Bx + sin(alpha).*By;
    % B_perpendicular = -sin(alpha).*Bx + cos(alpha).*By;

    % nu = 1/(material.Mu0.*material.RelativePermeability);
    % H_parallel = material.Hc;
    H_parallel = material.Coercivity;
    % H_perpendicular = nu.*B_perpendicular;
    H_perpendicular = 0;

    Hx =  cos(alpha).*H_parallel - sin(alpha).*H_perpendicular;
    Hy =  sin(alpha).*H_parallel + cos(alpha).*H_perpendicular;

    H_bot = cat(1, -Hy, Hx);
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
        error('int_gradv_H_bot: wrong number of output arguments')
    end
end