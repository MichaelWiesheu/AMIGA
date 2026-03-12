
function varargout = int_gradNi_n_gradNj_nbot (spu, spv, msh)

    gradu = permute(spu.shape_function_gradients, [1,2,5,3,4]); % [dim, nquad, v, u, nel]
    gradv = permute(spv.shape_function_gradients, [1,2,3,5,4]); % [dim, nquad, v, u, nel]

    n = permute(msh.normal, [1,2,5,4,3]);
    n_bot = n;
    n_bot(1,:) = -n(2,:);
    n_bot(2,:) = n(1,:);

    Ni_n = sum(gradu.*n, 1);
    Nj_nbot = sum(gradv.*n_bot, 1);

    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,5,2]);

    values = reshape(sum(Ni_n.*Nj_nbot.*jacdet, 2), [], 1);

    rows = reshape(repmat(permute(spv.connectivity, [1,3,2]), 1, size(spu.connectivity, 1), 1), [], 1);
    cols = reshape(repmat(permute(spu.connectivity, [3,1,2]), size(spv.connectivity, 1), 1, 1), [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, spu.ndof);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('int_gradNi_m_gradNj_nbot: wrong number of output arguments')
    end
end
