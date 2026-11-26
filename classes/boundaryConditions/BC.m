% BC: general abstract class for boundary conditions holding the necessary BC matrices. 
%
% INPUT:
%
%   parentElement:          any equation element that provides DOFs 
%   boundaryDOFs:           the DOF numbers which are being constraints by the boundary condition
%
% OUTPUT:
%
%   obj:    BC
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

classdef BC < handle
    properties (Access = public)
        Name;
        ParentElement;      % DAE_Element to apply the BC
        BoundaryDOFs;       % Alls DOFs of the boundary
        RemoveDOFs;         % DOFs which will be removed from the equation system
        KeepDOFs;           % DOFs which remain in the equation system
        C;                  % General boundary condition for C*y = b
        CK;                 % C(:, KeepDOFs)
        CR                  % C(:, RemoveDOFs)
    end

    methods (Abstract)
        [b, db]  = getBCvalues(obj, t)
    end

    methods (Access = public)
        function obj = BC(parentElement, boundaryDOFs)
            obj.ParentElement = parentElement;
            obj.BoundaryDOFs = reshape(boundaryDOFs, 1, []);
            % Check all other boundary conditions for consistency
            for iBC = 1:numel(obj.ParentElement.BoundaryConditions)
                checkBC = obj.ParentElement.BoundaryConditions(iBC).BoundaryCondition;
                % occupiedDOFs = intersect(obj.BoundaryDOFs, checkBC.RemoveDOFs, 'stable'); % TBD: return CK AND CR for this procedure, otherwise not correct G/H
                occupiedDOFs = intersect(obj.BoundaryDOFs, checkBC.BoundaryDOFs, 'stable');
                if ~isempty(occupiedDOFs)
                    obj.BoundaryDOFs = setdiff(obj.BoundaryDOFs, occupiedDOFs, 'stable');
                    disp(['Note: DOF(s) ' num2str(reshape(occupiedDOFs, 1, [])) ' were ignored in setting the boundary condition since they are alreay in use.'])
                end
            end
            parentElement.addBoundaryCondition(obj);
        end

        function [dofsD, dofsI]  = getBCindices(obj)
            dofsD = obj.RemoveDOFs;
            dofsI = obj.KeepDOFs;
        end

        function [G, H] = getBCmatrices(obj)
            H = inv(obj.CR);
            G = -H*obj.CK;
        end
    end
end