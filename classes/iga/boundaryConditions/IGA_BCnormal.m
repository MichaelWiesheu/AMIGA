% IGA_BCnormal: specific IGA implementation mechanical problems where the DOF movement is weakly constrainted to the 
% normal direction of the boundary
%
% INPUT:
%
%   region:                 the IGA_RegionMechanical the boundary condition is applied to
%   boundaryNumbers:        the boundary numbers the boundary condition is applied to
%
% OUTPUT:
%
%   obj:    IGA_BCnormal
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

% mechanical movement constrained to normal direction

classdef IGA_BCnormal < IGA_BC & BC
    properties
        BoundarySpace;
        BoundarySpaceTest;
        BoundaryMesh;
        BoundaryNumbers;
    end

    methods (Access = public)
        function obj = IGA_BCnormal(parentElement, boundaryNumbers)
            arguments
                parentElement IGA_RegionMechanical
                boundaryNumbers (1,:) double
            end

            boundaryPatchNumbers = parentElement.getBoundaryPatchNumbers(boundaryNumbers);
            boundaryDOFs = parentElement.getBoundaryDOFs(boundaryPatchNumbers);

            obj@BC(parentElement, boundaryDOFs);

            obj.BoundaryPatchNumbers = boundaryPatchNumbers;
            obj.BoundaryNumbers = boundaryNumbers;

            % generate scalar test space
            spaces = cell(obj.ParentElement.NumberPatches, 1);
            for iPatch = 1:obj.ParentElement.NumberPatches
                [knots, ~] = kntrefine (obj.ParentElement.Geometry(iPatch).nurbs.knots, obj.ParentElement.SubdivisionsPatches-1, obj.ParentElement.FormFunctionDegree, obj.ParentElement.FormFunctionDegree - 1);
                spaces{iPatch}  = sp_bspline(knots, obj.ParentElement.FormFunctionDegree, obj.ParentElement.Meshes.msh_patch{iPatch});
            end
            TestSpace = sp_multipatch(spaces, obj.ParentElement.Meshes, obj.ParentElement.PatchInterfaces, obj.ParentElement.BoundaryInterfaces);

            patches = vertcat(obj.ParentElement.PatchBoundaries(obj.BoundaryPatchNumbers).patches);
            MeshesEval = cell(numel(patches), 1);
            SpacesEval = cell(numel(patches), 1);
            SpacesTestEval = cell(numel(patches), 1);
            TestSpaceBoundaryDOFs = [];
            % Generate boundary Spaces and Meshes
            for iBnd = 1:numel(obj.BoundaryPatchNumbers)
                patchNr = obj.ParentElement.PatchBoundaries(obj.BoundaryPatchNumbers(iBnd)).patches;
                side = obj.ParentElement.PatchBoundaries(obj.BoundaryPatchNumbers(iBnd)).faces;
                MeshesEval{iBnd} = msh_eval_boundary_side(obj.ParentElement.Meshes.msh_patch{patchNr}, side);
                msh_side_int = msh_boundary_side_from_interior(obj.ParentElement.Meshes.msh_patch{patchNr}, side);
                space_side_int = obj.ParentElement.Spaces.sp_patch{patchNr}.constructor(msh_side_int);
                SpacesEval{iBnd} = sp_precompute(space_side_int, msh_side_int, 'value', true, 'gradient', true);
                space_test_side_int = TestSpace.sp_patch{patchNr}.constructor(msh_side_int);
                SpacesTestEval{iBnd}  = sp_precompute(space_test_side_int, msh_side_int, 'value', true, 'gradient', true);
                % boundary dofs for test space
                bndNr = obj.BoundaryPatchNumbers(iBnd);
                localDOFS = TestSpace.boundary.gnum{bndNr};
                globalDOFS = TestSpace.boundary.dofs(localDOFS);
                TestSpaceBoundaryDOFs = union(TestSpaceBoundaryDOFs, globalDOFS);
            end

            obj.BoundaryMesh = MESH_2D(MeshesEval);
            obj.BoundarySpace = SPACE_2D(SpacesEval, obj.ParentElement.Spaces.gnum(patches), obj.ParentElement.Spaces.ncomp);
            obj.BoundarySpaceTest = SPACE_2D(SpacesTestEval, TestSpace.gnum(patches), 1);
            
            C_boundary = int_u_nbot_v(obj.BoundarySpace, obj.BoundarySpaceTest, obj.BoundaryMesh);

            obj.C = sparse(numel(TestSpaceBoundaryDOFs), obj.ParentElement.Spaces.ndof);
            [~,localIndices,~] = intersect(obj.BoundarySpaceTest.gnum, TestSpaceBoundaryDOFs);
            obj.C(:, obj.BoundarySpace.gnum) = C_boundary(localIndices, :);
            % matrix that may remove DOFs without clashing with other BCs

            bndDOFs = obj.BoundaryDOFs;

            C_used = full(obj.C(:, bndDOFs));
            % find best suitable columns for removing dofs
            [~,~,p] = qr(C_used, 'vector');
 
            obj.RemoveDOFs = sort(bndDOFs(p(1:size(C_used,1))));
            obj.KeepDOFs = setdiff(1:obj.ParentElement.NumberDOF, obj.RemoveDOFs);
            
            obj.CR = obj.C(:, obj.RemoveDOFs);
            obj.CK = obj.C(:, obj.KeepDOFs);

            obj.PlotColor = TUDa_getColor("3c");
        end

        function [b, db]  = getBCvalues(obj, t)
            b = sparse(numel(obj.RemoveDOFs), 1);
            db = sparse(numel(obj.RemoveDOFs), 1);
        end
    end
end

