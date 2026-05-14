% TBD 

function varargout = int_d_du_gradu_u_kappa_gradv(spu, spv, msh, t, material)
    tel = zeros(size(spu.connectivity));
    for iel = 1:msh.nel
        tel(:, iel) = t(spu.connectivity(:, iel));
    end

    gradNi = permute(spv.shape_function_gradients, [1,2,3,5,4]); % [dim, nquad, i, j, nel]
    gradNj = permute(spu.shape_function_gradients, [1,2,5,3,4]); % [dim, nquad, i, j, nel]
    Nj = permute(spu.shape_functions, [4,1,5,2,3]);

    gradNj_tj = sum(gradNj.*permute(tel, [3,4,5,1,2]), 4);
    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,5,2]);

    T = sum(Nj.*permute(tel, [3,4,5,1,2]), 4);    
    kappa = material.getConductivity(T);
    dkappadT = material.getKappaPrime(T);

    values = reshape(sum(sum(gradNi.*gradNj, 1).*kappa.*jacdet + sum(gradNi.*gradNj_tj, 1).*Nj.*jacdet.*dkappadT, 2), [], 1);

    rows = reshape(repmat(permute(spv.connectivity, [1,3,2]), 1, size(spu.connectivity, 1), 1), [], 1);
    cols = reshape(repmat(permute(spu.connectivity, [3,1,2]), size(spv.connectivity, 1), 1, 1), [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, spu.ndof);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('int_d_du_gradu_u_kappa_gradv: wrong number of output arguments')
    end
end
