% int_L2: calculate the L2 error of numerical and analytical solutions
% 
%   L2 = int_L2 (spu, spv, msh, func);
%
% INPUT:
%
%   spu:   structure representing the space of test functions (see SPACE_2D)
%   msh:   structure containing the domain partition and the quadrature rule (see MESH_2D)
%   u:     solution vector of the discrete problem
%   u_ana: analytical solution
%
% OUTPUT:
%
%   L2:    L2 error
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


function L2 = int_L2(spu, msh, u, u_ana)
    uel = zeros(size(spu.connectivity));
    for iel = 1:msh.nel
        uel(:, iel) = u(spu.connectivity(:, iel));
    end

     % ndim x nqn x 1 x nu x nel
    shpu = reshape(spu.shape_functions, spu.ncomp, msh.nqn, spu.nsh_max, msh.nel);
    u1 = sum(shpu.*permute(uel, [3,4,1,2]), 3);

    for idim = 1:msh.rdim
        x{idim} = reshape (msh.geo_map(idim,:,:), msh.nqn, msh.nel);
    end
    u2 = u_ana(x{:});  % [ncomp, nqn, nel]
    u2 = reshape (u2, spu.ncomp, msh.nqn, 1, msh.nel);

    jacdet = permute(msh.quad_weights.*msh.jacdet, [3,1,4,2]);

    L2 = sum((u1-u2).^2.*jacdet, [1,2,3,4]).^0.5;
end

