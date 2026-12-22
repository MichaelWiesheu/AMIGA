% FEM_BCfloating: specific FEM implementation for floating boundary conditions
%
% INPUT:
%
%   region:             the FEM_Region the boundary condition is applied to
%   boundaryNumbers:    the boundary numbers the boundary condition is applied to
%
% OUTPUT:
%
%   obj:    FEM_BCfloating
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


classdef FEM_BCfloating < FEM_BC & BC_Floating

    methods (Access = public)
        function obj = FEM_BCfloating(parentElement, boundaryNumbers)
            
            sideDOFs = parentElement.getBoundaryDOFs(boundaryNumbers);

            obj@BC_Floating(parentElement, sideDOFs);

            obj.BoundaryNumbers = boundaryNumbers;
            obj.PlotColor = TUDa_getColor("10a");
        end
    end
end