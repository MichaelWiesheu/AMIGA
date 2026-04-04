% int_Br_Bt_dOmega: Arkkio method for torque calculaton
%
% INPUT:
%
%   spu:   structure representing the function space (see sp_scalar/sp_evaluate_col)
%   msh:   structure containing the domain partition and the quadrature rule (see msh_cartesian/msh_evaluate_col)
%   a:    vector or matrix holding the solution for Az (ndof x nTimes)

function T = int_Br_Bt_dOmega (spu, msh, a)

    a_el = zeros(size(spu.connectivity, 1), size(spu.connectivity, 2), size(a, 2));
    for iel = 1:msh.nel
        a_el(:, iel, :) = a(spu.connectivity(:, iel), :);
    end
    a_el = permute(a_el, [4,5,1,2,3]);

    gradu = spu.shape_function_gradients;

    jacdet = permute(msh.jacdet, [3,1,4,2]);
    weights = permute(msh.quad_weights, [3,1,4,2]);

    angles = atan2(msh.geo_map(2,:,:), msh.geo_map(1,:,:));
    normals = cat(1, cos(angles), sin(angles));
    normals = permute(normals, [1,2,4,3]);

    r = permute(sum(msh.geo_map.^2, 1).^0.5, [1,2,4,3]);

    % [-By; Bx];
    gradN_Az = sum(gradu.*a_el, 3);
    Bx = gradN_Az(2,:,:,:,:);
    By = -gradN_Az(1,:,:,:,:);

    Br = Bx.*normals(1,:,:,:,:) + By.*normals(2,:,:,:,:);
    Bt = -Bx.*normals(2,:,:,:,:) + By.*normals(1,:,:,:,:);

    T = reshape(sum(weights.*jacdet.*r.*Br.*Bt, [1,2,3,4]), 1, []);
end
