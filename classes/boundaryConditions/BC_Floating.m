% BC_Floating: general BC class for floating boundary conditions in strong form, i.e., all DOFs have the same constant value,
% which is not known beforehand
%
% INPUT:
%
%   parentElement:          any equation element that provides DOFs 
%   boundaryDOFs:           the DOF numbers of the boundary
%
% OUTPUT:
%
%   obj:    BC_Floating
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


classdef BC_Floating < BC
    properties (Access = public)
        
    end

    methods (Access = public)
        function obj = BC_Floating(parentElement, boundaryDOFs)
            obj@BC(parentElement, boundaryDOFs);
            obj.RemoveDOFs = obj.BoundaryDOFs(2:end);
            obj.KeepDOFs = setdiff(1:parentElement.NumberDOF, obj.RemoveDOFs);

            obj.Name = "Floating";

            C = sparse(numel(obj.BoundaryDOFs)-1, parentElement.NumberDOF);
            C(:, obj.BoundaryDOFs(1:end-1)) = diag(ones(numel(obj.BoundaryDOFs)-1, 1));
            C(:, obj.BoundaryDOFs(2:end)) = C(:, obj.BoundaryDOFs(2:end)) - diag(ones(numel(obj.BoundaryDOFs)-1, 1));

            obj.CK = C(:, obj.KeepDOFs);
            obj.CR = C(:, obj.RemoveDOFs);
        end

        function [b, db]  = getBCvalues(obj, t)
            b = zeros(numel(obj.RemoveDOFs),1);
            db = zeros(numel(obj.RemoveDOFs),1);
        end
    end
end