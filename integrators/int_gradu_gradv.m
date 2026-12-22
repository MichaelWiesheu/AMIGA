% int_gradu_gradv: assemble the stiffness matrix K = [k(i,j)], with  k(i,j) = (func grad u_j, grad v_i)
% 
%   mat = int_gradu_gradv (spu, spv, msh, func);
%   [rows, cols, values] = int_gradu_gradv (spu, spv, msh, func);
%
% INPUT:
%
%   spv:   structure representing the space of trial functions (see SPACE_2D)
%   spu:   structure representing the space of test functions (see SPACE_2D)
%   msh:   structure containing the domain partition and the quadrature rule (see MESH_2D)
%   func:  space dependent function
%
% OUTPUT:
%
%   K:     assembled stiffness matrix
%
% Copyright (C) 2026 Michael Wiesheu
%
%    This program is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.

%    This program is distributed in the hope that it will be useful, 
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with this program.  If not, see <http://www.gnu.org/licenses/>.


function varargout = int_gradu_gradv(spu, spv, msh, func)
    if ~exist("func", "var")
        func = @(x,y,z) ones(size(x));
    end
    if isnumeric(func)
        func = @(x,y,z) func*ones(size(x));
    end
    for idim = 1:msh.rdim
      x{idim} = reshape (msh.geo_map(idim,:,:), msh.nqn, msh.nel);
    end
    coef = permute(func(x{:}), [3,1,4,5,2]);

    gradu = permute(spu.shape_function_gradients, [1,2,5,3,4]); % [dim, nquad, v, u, nel]
    gradv = permute(spv.shape_function_gradients, [1,2,3,5,4]); % [dim, nquad, v, u, nel]

    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,5,2]);

    values = reshape(sum(sum(gradu.*gradv, 1).*jacdet.*coef, 2), [], 1);

    rows = reshape(repmat(permute(spv.connectivity, [1,3,2]), 1, size(spu.connectivity, 1), 1), [], 1);
    cols = reshape(repmat(permute(spu.connectivity, [3,1,2]), size(spv.connectivity, 1), 1, 1), [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, spu.ndof);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('int_gradu_gradv: wrong number of output arguments')
    end
end
