% IGA_BCperiodic: specific IGA implementation for strong periodic boundary conditions
%
% INPUT:
%
%   region:             the IGA_Region the boundary condition is applied to
%   sidesOne:           the boundary numbers of side 1
%   sidesTwo:           the boundary numbers of side 2
%
% OUTPUT:
%
%   obj:    IGA_BCperiodic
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

classdef IGA_BCperiodic < IGA_BC & BC_Periodic

    methods (Access = public)
        function obj = IGA_BCperiodic(parentElement, sidesOne, sidesTwo)
            arguments
                parentElement IGA_Region
                sidesOne (1,:) double
                sidesTwo (1,:) double
            end
            
            bndPatchesOne = parentElement.getBoundaryPatchNumbers(sidesOne);
            bndPatchesTwo = parentElement.getBoundaryPatchNumbers(sidesTwo);
            [sideOneDOFs, sideTwoDOFs] = parentElement.getBoundaryDOFsperiodic(bndPatchesOne, bndPatchesTwo);

            obj@BC_Periodic(parentElement, sideOneDOFs, sideTwoDOFs);

            obj.BoundaryPatchNumbers = union(bndPatchesOne, bndPatchesTwo);
            obj.PlotColor = TUDa_getColor("7b");
        end
    end
end