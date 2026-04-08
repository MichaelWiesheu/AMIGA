% Only constant values allowed for now in space and time

classdef IGA_Robin < EQS_Element
    properties (Access = public)
        PatchBoundaries;
        PlotColor;
        Region;
        BoundaryMesh;
        BoundarySpace;
        ReferenceValue;
        Flux;
        ConvectionCoefficient;
    end

    methods (Access = public)
        function obj = IGA_Robin(region, boundaryNumbers, args)
            arguments
                region IGA_Region
                boundaryNumbers (1,:) double;
                args.ReferenceValue = 0;
                args.Flux = 0;
                args.ConvectionCoefficient = 0;
            end
            if args.Flux == 0
                fprintf('IGA_Robin: Flux is zero. This corresponds to a Robin Boundary Condition without additional flux. \n')
            end
            if args.ConvectionCoefficient == 0 || args.ReferenceValue == 0
                fprintf('IGA_Robin: Convection coefficient is zero. This corresponds to a Neumann Boundary Condition.\n')
            end
            obj.ReferenceValue = args.ReferenceValue;
            obj.ConvectionCoefficient = args.ConvectionCoefficient;
            obj.Flux = args.Flux;

            obj.NumberDOF = 0;
            obj.Region = region;
            
            obj.PatchBoundaries = region.getBoundaryPatchNumbers(boundaryNumbers);
            obj.PlotColor = TUDa_getColor("10b");

            patches = vertcat(obj.Region.PatchBoundaries(obj.PatchBoundaries).patches);
            MeshesEval = cell(numel(patches), 1);
            SpacesEval = cell(numel(patches), 1);
            % Generate Spaces and Meshes
            for iBnd = 1:numel(obj.PatchBoundaries)
                patch = obj.Region.PatchBoundaries(obj.PatchBoundaries(iBnd)).patches;
                side = obj.Region.PatchBoundaries(obj.PatchBoundaries(iBnd)).faces;
                MeshesEval{iBnd} = msh_eval_boundary_side(obj.Region.Meshes.msh_patch{patch}, side);
                msh_side_int = msh_boundary_side_from_interior(obj.Region.Meshes.msh_patch{patch}, side);
                space = obj.Region.Spaces.sp_patch{patch}.constructor(msh_side_int);
                SpacesEval{iBnd} = sp_precompute(space, msh_side_int, 'value', true, 'gradient', true);
            end
            obj.BoundaryMesh = MESH_2D(MeshesEval);
            obj.BoundarySpace = SPACE_2D(SpacesEval, obj.Region.Spaces.gnum(patches), obj.Region.Spaces.ncomp);

            obj.addExternalElement(region, obj.BoundarySpace.gnum);
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
            Mlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
            if nargout == 2
                Klin = obj.Region.Length*int_u_v(obj.BoundarySpace, obj.BoundarySpace, obj.BoundaryMesh, obj.ConvectionCoefficient);
            end
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext, obj.NumberDOFext);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOFext, 1);
            if nargout == 2
                Flin = -obj.Region.Length*int_f_v(obj.BoundarySpace, obj.BoundaryMesh, obj.ConvectionCoefficient*obj.ReferenceValue + obj.Flux);
            end
        end

        function postprocess(obj, t, ys, ysprime)
            % TBD energy flow: Int gamma * (Tref-T) + h dG
        end
    end
end