% int_Omega: calculate the length/area/volume of the mesh
%
%   vol = int_Omega (msh);
%
% INPUT:
%    msh:   structure containing the domain partition and the quadrature rule (see MESH_2D)
%
% OUTPUT:
%
%   vol:    volume/area/length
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

function vol = int_Omega(msh)

    vol = sum(msh.jacdet.*msh.quad_weights, 'all');

end

