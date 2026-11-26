% IGA_BCrotationMech: specific IGA implementation for rotational symmetry of mechanical problems
%
% INPUT:
%
%   region:             the IGA_RegionMechanical the boundary condition is applied to
%   sidesOne:           the side numbers of side one
%   sidesTwo:           the side numbers of side two
%
% OUTPUT:
%
%   obj:    IGA_BCrotationMech
%
% See also: BC_RotationMech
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

classdef IGA_BCrotationMech < IGA_BC & BC_RotationMech

    methods (Access = public)
        function obj = IGA_BCrotationMech(parentElement, sidesOne, sidesTwo)
            arguments
                parentElement IGA_RegionMechanical
                sidesOne (1,:) double
                sidesTwo (1,:) double
            end

            boundaryPatchNumbersLeft = parentElement.getBoundaryPatchNumbers(sidesOne);
            boundaryPatchNumbersRight = parentElement.getBoundaryPatchNumbers(sidesTwo);

            % check first patch on left side and find rotation angle
            patchNr = parentElement.PatchBoundaries(boundaryPatchNumbersLeft(1)).patches;
            side = parentElement.PatchBoundaries(boundaryPatchNumbersLeft(1)).faces;
            msh_boundary = msh_eval_boundary_side(parentElement.Meshes.msh_patch{patchNr}, side);
            anglesBnd = atan2(msh_boundary.geo_map(2,:,:), msh_boundary.geo_map(1,:,:));
            angleLeft = anglesBnd(1);
            assert(all(abs(anglesBnd - angleLeft) < 1e-10, "all"), "The mapping for the left boundary must have the same angular position!");
            
            % check first patch on right side and find rotation angle
            patchNr = parentElement.PatchBoundaries(boundaryPatchNumbersRight(1)).patches;
            side = parentElement.PatchBoundaries(boundaryPatchNumbersRight(1)).faces;
            msh_boundary = msh_eval_boundary_side(parentElement.Meshes.msh_patch{patchNr}, side);
            anglesBnd = atan2(msh_boundary.geo_map(2,:,:), msh_boundary.geo_map(1,:,:));
            angleRight = anglesBnd(1);
            assert(all(abs(anglesBnd - angleRight) < 1e-10, "all"), "The mapping for the right boundary must have the same angular position!");

            angle = angleLeft -angleRight;

            [leftDOFsX, leftDOFsY, rightDOFsX, rightDOFsY]  = parentElement.getBoundaryDOFsperiodic(boundaryPatchNumbersLeft, boundaryPatchNumbersRight);

            obj@BC_RotationMech(parentElement, leftDOFsX, leftDOFsY, rightDOFsX, rightDOFsY, angle);

            obj.BoundaryPatchNumbers = union(boundaryPatchNumbersLeft, boundaryPatchNumbersRight);
            obj.PlotColor = TUDa_getColor("3c");
        end
    end
end

