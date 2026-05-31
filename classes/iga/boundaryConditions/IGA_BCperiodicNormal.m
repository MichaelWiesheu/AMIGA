classdef IGA_BCperiodicNormal < IGA_BC & BC_PeriodicNormal

    methods (Access = public)
        function obj = IGA_BCperiodicNormal(parentElement, leftSides, rightSides)

            boundaryPatchNumbersLeft = parentElement.getBoundaryPatchNumbers(leftSides);
            boundaryPatchNumbersRight = parentElement.getBoundaryPatchNumbers(rightSides);

            % check first patch on left side and find rotation angle
            patchNr = parentElement.PatchBoundaries(boundaryPatchNumbersLeft(1)).patches;
            side = parentElement.PatchBoundaries(boundaryPatchNumbersLeft(1)).faces;
            msh_boundary = msh_eval_boundary_side(parentElement.Meshes.msh_patch{patchNr}, side);
            nLeft = msh_boundary.normal(1:2,1,1);
            assert(all(abs(nLeft - msh_boundary.normal) < 1e-10, "all"), "The mapping for the left boundary must have the same normals!");
            
            % check first patch on right side and find rotation angle
            patchNr = parentElement.PatchBoundaries(boundaryPatchNumbersRight(1)).patches;
            side = parentElement.PatchBoundaries(boundaryPatchNumbersRight(1)).faces;
            msh_boundary = msh_eval_boundary_side(parentElement.Meshes.msh_patch{patchNr}, side);
            nRight = msh_boundary.normal(1:2,1,1);
            assert(all(abs(nRight - msh_boundary.normal) < 1e-10, "all"), "The mapping for the right boundary must have the same normals!");

            [leftDOFsX, leftDOFsY, rightDOFsX, rightDOFsY]  = parentElement.getBoundaryDOFsperiodic(boundaryPatchNumbersLeft, boundaryPatchNumbersRight);

            obj@BC_PeriodicNormal(parentElement, leftDOFsX, leftDOFsY, rightDOFsX, rightDOFsY, nLeft, nRight);

            obj.BoundaryPatchNumbers = union(boundaryPatchNumbersLeft, boundaryPatchNumbersRight);
            obj.PlotColor = TUDa_getColor("11c");
        end
    end
end

