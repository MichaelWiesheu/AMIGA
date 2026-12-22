% int_f_v: assemble the right-hand side vector r = [r(i)], with  r(i) = (f, v_i).
% 
%   rhs = int_f_v (spv, msh, func);
%   [rows, cols, values] = int_f_v (spv, msh, func);
%
% INPUT:
%
%   spv:   structure representing the space of test functions (see SPACE_2D)
%   msh:   structure containing the domain partition and the quadrature rule (see MESH_2D)
%   func:  space dependent function
%
% OUTPUT:
%
%   f:     assembled right-hand side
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


function varargout = int_f_v (spv, msh, func)
    if ~exist("func", "var")
        func = @(x,y,z) repmat(reshape(ones(size(x)), [1, size(x)]), spv.ncomp, 1, 1);
    end
    if isnumeric(func)
        func = @(x,y,z) func*repmat(reshape(ones(size(x)), [1, size(x)]), spv.ncomp, 1, 1);
    end
    for idim = 1:msh.rdim
        x{idim} = reshape (msh.geo_map(idim,:,:), msh.nqn, msh.nel);
    end
    coeff = func(x{:});  % [ncomp, nqn, nel]
    coeff = reshape (coeff, spv.ncomp, msh.nqn, 1, msh.nel);
    
    shpv  = reshape (spv.shape_functions, spv.ncomp, msh.nqn, spv.nsh_max, msh.nel); % [ncomp, nqn, nv, nel]
    
    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,2]);
    
    % values = reshape(sum(sum(shpv.*coeff, 1) .* jacdet, 2), [], 1);
    values = reshape(sum(shpv.*coeff.* jacdet, 2), [], 1);
    
    rows = reshape(permute(spv.connectivity, [3,1,2]), [], 1);
    cols = ones(size(rows));
    
    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, 1);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('int_f_v: wrong number of output arguments')
    end
end

