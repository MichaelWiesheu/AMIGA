% BC_PeriodicNormal: general BC class for periodic mechanical boundary conditions there uL . nL + uR . nR = 0
%
% INPUT:
%
%   parentElement:          any 2D mechanical region
%   leftDOFsX:              the DOF numbers for dim x on side 1
%   leftDOFsY:              the DOF numbers for dim y on side 1
%   rightDOFsX:             the DOF numbers for dim x on side 2
%   rightDOFsY:             the DOF numbers for dim y on side 2
%   nL:                     normal vector of side 1
%   nR:                     normal vector of side 2
%
% OUTPUT:
%
%   obj:    BC_PeriodicNormal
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


classdef BC_PeriodicNormal < BC
    properties (Access = public)
        LeftDOFs, RightDOFs;
        LeftDOFsX, LeftDOFsY;
        RightDOFsX, RightDOFsY;
    end

    methods (Access = public)
        function obj = BC_PeriodicNormal(parentElement, leftDOFsX, leftDOFsY, rightDOFsX, rightDOFsY, nL, nR)
            leftDOFsX = reshape(leftDOFsX, 1, []); leftDOFsY = reshape(leftDOFsY, 1, []);
            rightDOFsX = reshape(rightDOFsX, 1, []); rightDOFsY = reshape(rightDOFsY, 1, []);
            assert(isempty(intersect(union(leftDOFsX,leftDOFsX), union(leftDOFsY,leftDOFsY))), "Left and right DOFs must not be identical!");
            % Reduce DOFs for possible multiplicity with other Boundary Conditions
            obj@BC(parentElement, union([leftDOFsX, leftDOFsY], [rightDOFsX, rightDOFsY]));
            obj.LeftDOFsX = intersect(leftDOFsX, obj.BoundaryDOFs, 'stable');
            obj.LeftDOFsY = intersect(leftDOFsY, obj.BoundaryDOFs, 'stable');
            obj.RightDOFsX = intersect(rightDOFsX, obj.BoundaryDOFs, 'stable');
            obj.RightDOFsY = intersect(rightDOFsY, obj.BoundaryDOFs, 'stable');
            obj.LeftDOFs = [obj.LeftDOFsX, obj.LeftDOFsY];
            obj.RightDOFs = [obj.RightDOFsX, obj.RightDOFsY];

            % only set LeftDOFsX as the remove DOFs
            if nL(1) ~= 0
                obj.RemoveDOFs = obj.LeftDOFsX;
            elseif nL(2) ~= 0
                obj.RemoveDOFs = obj.LeftDOFsY;
            else
                error("Give a non-zero vector for the normals!")
            end
            % all others we keep
            obj.KeepDOFs = setdiff((1:obj.ParentElement.NumberDOF), obj.RemoveDOFs);
            obj.Name = "PeriodicNormal";

            Cleft = sparse(1:numel(obj.LeftDOFsX), obj.LeftDOFsX, nL(1), numel(obj.LeftDOFsX), parentElement.NumberDOF) + ...
                    sparse(1:numel(obj.LeftDOFsY), obj.LeftDOFsY, nL(2), numel(obj.LeftDOFsY), parentElement.NumberDOF);
            Cright = sparse(1:numel(obj.RightDOFsX), obj.RightDOFsX, nR(1), numel(obj.RightDOFsX), parentElement.NumberDOF) + ...
                     sparse(1:numel(obj.RightDOFsY), obj.RightDOFsY, nR(2), numel(obj.RightDOFsY), parentElement.NumberDOF);
            obj.C = Cleft + Cright;

            obj.CK = obj.C(:, obj.KeepDOFs);
            obj.CR = obj.C(:, obj.RemoveDOFs);
        end

        function [b, db]  = getBCvalues(obj, t)
            b = sparse(numel(obj.RemoveDOFs), 1);
            db = sparse(numel(obj.RemoveDOFs), 1);
        end
    end
end