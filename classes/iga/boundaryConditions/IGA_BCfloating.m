% IGA_BCfloating: specific IGA implementation for floating boundary conditions
%
% INPUT:
%
%   region:             the IGA_Region the boundary condition is applied to
%   boundaryNumbers:    the boundary numbers the boundary condition is applied to
%
% OUTPUT:
%
%   obj:    IGA_BCfloating
%
% See also: BC_Floating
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

classdef IGA_BCfloating < IGA_BC & BC_Floating

    methods (Access = public)
        function obj = IGA_BCfloating(parentElement, boundaryNumbers)
            arguments
                parentElement IGA_Region
                boundaryNumbers (1,:) double
            end

            boundaryPatchNumbers = parentElement.getBoundaryPatchNumbers(boundaryNumbers);
            sideDOFs = parentElement.getBoundaryDOFs(boundaryPatchNumbers);

            obj@BC_Floating(parentElement, sideDOFs);

            obj.BoundaryPatchNumbers = boundaryPatchNumbers;
            obj.PlotColor = TUDa_getColor("10a");
        end
    end
end