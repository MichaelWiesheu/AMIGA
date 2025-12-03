% TBD weak projection of normal alignment of deformation

function varargout = int_u_nbot_v(spu, spv, msh)

    % ndim x nqn x 1 x nu x nel
    shpu = reshape(spu.shape_functions, spu.ncomp, msh.nqn, 1, spu.nsh_max, msh.nel);
    % 1 x nqn x nv x 1 x nel
    shpv = reshape(spv.shape_functions, 1, msh.nqn, spv.nsh_max, 1, msh.nel); 
    jacdet = permute(msh.quad_weights.*msh.jacdet, [3,1,4,5,2]);

    nbot = permute(cat(1, -msh.normal(2,:,:), msh.normal(1,:,:)), [1,2,4,5,3]);
    
    values = sum(shpu.*nbot.*shpv.*jacdet, [1,2]);
    values = permute(values, [3,4,5,1,2]);

    rows = reshape(repmat(permute(spv.connectivity, [1,3,2]), 1, size(spu.connectivity, 1), 1), [], 1);
    cols = reshape(repmat(permute(spu.connectivity, [3,1,2]), size(spv.connectivity, 1), 1, 1), [], 1);

    rows = reshape(rows, [], 1);
    cols = reshape(cols, [], 1);
    values = reshape(values, [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, spu.ndof);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('int_Ni_nbot: wrong number of output arguments')
    end
end

