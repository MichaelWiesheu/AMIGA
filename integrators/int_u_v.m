% tbd, own implementation

function varargout = int_u_v(spu, spv, msh, func)
    if ~exist("func", "var")
        func = @(x,y,z) ones(size(x));
    end
    if isnumeric(func)
        func = @(x,y,z) func*ones(size(x));
    end
    for idim = 1:msh.rdim
      x{idim} = reshape (msh.geo_map(idim,:,:), msh.nqn, msh.nel);
    end
    coef = permute(func(x{:}), [3,4,1,5,6,2]);

    shpv = reshape (spv.shape_functions, spv.ncomp, 1, msh.nqn, spv.nsh_max, 1, msh.nel); % [dimv, 1, nquad, v, 1, nel]
    shpu = reshape (spu.shape_functions, 1, spu.ncomp, msh.nqn, 1, spu.nsh_max, msh.nel); % [1, dimu, nquad, 1, u, nel]

    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,4,1,5,6,2]);

    values = reshape(sum(shpu.*shpv.*jacdet.*coef, 3), [], 1);

    rows = reshape(repmat(permute(spv.connectivity, [1,4,2,5,3]), 1, size(spu.connectivity, 1), 1, size(spu.connectivity, 2), 1), [], 1);
    cols = reshape(repmat(permute(spu.connectivity, [4,1,5,2,3]), size(spv.connectivity, 1), 1, size(spv.connectivity, 2), 1, 1), [], 1);

    % rows = reshape(repmat(permute(spv.connectivity, [3,4,5,1,6,2]), 1, spu.ncomp, 1, 1, spu.nsh_max), [], 1);
    % cols = reshape(repmat(permute(spu.connectivity, [4,3,5,6,1,2]), spv.ncomp, 1, 1, spv.nsh_max, 1), [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, spu.ndof);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('int_u_v: wrong number of output arguments')
    end
end
