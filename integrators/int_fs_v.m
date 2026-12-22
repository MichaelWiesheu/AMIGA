% int_fs_v: assemble the right-hand side vector r = [r(i,j)], with  r(i,j) = (f_j, v_i) for multiple
% functions f_j at once
% 
%   rhs = int_fs_v (spv, msh, fs);
%   [rows, cols, values] = int_f_v (spv, msh, fs);
%
% INPUT:
%
%   spv:   structure representing the space of test functions (see SPACE_2D)
%   msh:   structure containing the domain partition and the quadrature rule (see MESH_2D)
%   func:  space dependent function
%
% OUTPUT:
%
%   fs:     assembled right-hand side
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


function varargout = int_fs_v (spv, msh, fs)

    for idim = 1:msh.rdim
        x{idim} = reshape (msh.geo_map(idim, :, :), msh.nqn, msh.nel);
    end    
    fev = fs (x{:});
    nfs = size(fev, 1);

    jacdet = permute(msh.jacdet .* msh.quad_weights, [3,1,4,2]);

    shpv = permute(spv.shape_functions, [4,1,2,3]); % [1, nquad, v, nel]

    values = reshape(sum(jacdet.*shpv.*permute(fev, [1,2,4,3]), 2), [], 1);

    rows = reshape(repmat(permute(spv.connectivity, [3,1,2]), nfs, 1, 1), [], 1);
    cols = reshape(repmat((1:nfs)', 1, size(spv.connectivity, 1), msh.nel), [], 1);

    if (nargout == 1 || nargout == 0)
        varargout{1} = sparse (rows, cols, values, spv.ndof, nfs);
    elseif (nargout == 3)
        varargout{1} = rows;
        varargout{2} = cols;
        varargout{3} = values;
    else
        error('op_fs_v: wrong number of output arguments')
    end
end
