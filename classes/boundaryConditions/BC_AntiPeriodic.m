% BC_AntiPeriodic: general BC class for antiperiodic boundary conditions in strong form u_1 = -u_2
%
% INPUT:
%
%   parentElement:          any equation element that provides DOFs 
%   sideOneDOFs:            the DOF numbers of the first side
%   sideTwoDOFs:            the DOF numbers of the second side
%
% OUTPUT:
%
%   obj:    BC_AntiPeriodic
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

classdef BC_AntiPeriodic < BC
    properties (Access = public)
        SideOneDOFs, 
        SideTwoDOFs;
    end

    methods (Access = public)
        function obj = BC_AntiPeriodic(parentElement, sideOneDOFs, sideTwoDOFs)
            sideOneDOFs = reshape(sideOneDOFs, 1, []); sideTwoDOFs = reshape(sideTwoDOFs, 1, []);
            assert(isempty(intersect(sideOneDOFs, sideTwoDOFs)), "DOFs of both sides must not intersect!");
            % Reduce DOFs for possible multiplicity with other Boundary Conditions
            obj@BC(parentElement, union(sideOneDOFs, sideTwoDOFs, 'stable'));
            obj.SideOneDOFs = intersect(sideOneDOFs, obj.BoundaryDOFs, 'stable');
            obj.SideTwoDOFs = intersect(sideTwoDOFs, obj.BoundaryDOFs, 'stable');
            % only set SideOneDOFs as the DOFs which should be removed
            obj.RemoveDOFs = obj.SideOneDOFs;
            % all others are independent
            obj.KeepDOFs = setdiff((1:obj.ParentElement.NumberDOF), obj.RemoveDOFs);
            obj.Name = "AntiPeriodic";

            C = sparse(repmat(1:numel(obj.SideOneDOFs), 1, 2), [obj.SideOneDOFs, obj.SideTwoDOFs], ...
                ones(1, numel(obj.SideOneDOFs)+numel(obj.SideTwoDOFs)), ...
                numel(obj.RemoveDOFs), numel(obj.RemoveDOFs)+numel(obj.KeepDOFs));
            obj.CK = C(:, obj.KeepDOFs);
            obj.CR = C(:, obj.RemoveDOFs);
        end

        function [b, db]  = getBCvalues(obj, t)
            b = sparse(numel(obj.RemoveDOFs), 1);
            db = sparse(numel(obj.RemoveDOFs), 1);
        end
    end
end