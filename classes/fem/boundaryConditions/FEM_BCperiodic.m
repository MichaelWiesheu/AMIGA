% FEM_BCperiodic: specific FEM implementation for periodic boundary conditions
%
% INPUT:
%
%   region:             the FEM_Region the boundary condition is applied to
%   sidesOne:           the side numbers of side one
%   sidesTwo:           the side numbers of side two
%
% OUTPUT:
%
%   obj:    FEM_BCperiodic
%
% See also: BC_Periodic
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


classdef FEM_BCperiodic < FEM_BC & BC_Periodic

    methods (Access = public)
        function obj = FEM_BCperiodic(parentElement, sidesOne, sidesTwo)
            
            [leftDOFs, rightDOFs] = parentElement.getBoundaryDOFsperiodic(sidesOne, sidesTwo);

            obj@BC_Periodic(parentElement, leftDOFs, rightDOFs);

            obj.BoundaryNumbers = union(sidesOne, sidesTwo);
            obj.PlotColor = TUDa_getColor("7b");
        end
    end
end