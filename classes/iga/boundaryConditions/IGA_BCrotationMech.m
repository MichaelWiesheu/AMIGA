classdef IGA_BCrotationMech < IGA_BC & BC_RotationMech

    methods (Access = public)
        function obj = IGA_BCrotationMech(parentElement, leftSides, rightSides)

            boundaryPatchNumbersLeft = parentElement.getBoundaryPatchNumbers(leftSides);
            boundaryPatchNumbersRight = parentElement.getBoundaryPatchNumbers(rightSides);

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

