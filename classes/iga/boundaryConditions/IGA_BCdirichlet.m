classdef IGA_BCdirichlet < IGA_BC & BC_Dirichlet
    properties
        BoundarySpace;                  % Combined space for all functions
        BoundaryMesh;                   % Combined mesh for all meshes
        ConstRHS;                       % int(f*v) for constant f to avoid multiple evaluations
    end

    methods (Access = public)
        function obj = IGA_BCdirichlet(parentElement, boundaryNumbers, args)
            arguments
                parentElement IGA_Region
                boundaryNumbers 
                % for transient problems, derivative needs to be given: 
                % value = @(t) @(x,y) function of size x, depending of t, x, y
                % dvalue = @(t) @(x,y) function of size x, depending of t, x, y
                % for static problems:
                % value = @(x,y) function of size x
                % value = const
                args.Value = 0;
                args.DerValue = 0;
            end
            boundaryPatchNumbers = parentElement.getBoundaryPatchNumbers(boundaryNumbers);
            dDOFs = parentElement.getBoundaryDOFs(boundaryPatchNumbers);
            
            obj@BC_Dirichlet(parentElement, dDOFs, Value=args.Value, DerValue=args.DerValue);
            obj.BoundaryPatchNumbers = boundaryPatchNumbers;
            obj.PlotColor = TUDa_getColor("2b");
            MeshesEval = cell(numel(boundaryPatchNumbers), 1);
            SpacesEval = cell(numel(boundaryPatchNumbers), 1);
            patches = vertcat(parentElement.PatchBoundaries(boundaryPatchNumbers).patches);
            % Generate Spaces and Meshes
            for iBnd = 1:numel(boundaryPatchNumbers)
                patch = parentElement.PatchBoundaries(boundaryPatchNumbers(iBnd)).patches;
                side = parentElement.PatchBoundaries(boundaryPatchNumbers(iBnd)).faces;
                MeshesEval{iBnd} = msh_eval_boundary_side(parentElement.Meshes.msh_patch{patch}, side);
                msh_side_int = msh_boundary_side_from_interior(parentElement.Meshes.msh_patch{patch}, side);
                space = parentElement.Spaces.sp_patch{patch}.constructor(msh_side_int);
                SpacesEval{iBnd} = sp_precompute(space, msh_side_int, 'value', true, 'gradient', true);
            end
            obj.BoundaryMesh = MESH_2D(MeshesEval);
            obj.BoundarySpace = SPACE_2D(SpacesEval, parentElement.Spaces.gnum(patches), parentElement.Spaces.ncomp);

            % Generate IGA projection matrix:
            M = sparse(parentElement.NumberDOF, parentElement.NumberDOF);
            M(obj.BoundarySpace.gnum, obj.BoundarySpace.gnum) = parentElement.Length*int_u_v(obj.BoundarySpace, obj.BoundarySpace, obj.BoundaryMesh);
            % Precalculate rhs for spatially constant values
            obj.ConstRHS = sparse(parentElement.NumberDOF, 1);       
            obj.ConstRHS(obj.BoundarySpace.gnum) = parentElement.Length*int_f_v(obj.BoundarySpace, obj.BoundaryMesh);

            obj.CR = M(obj.RemoveDOFs, obj.RemoveDOFs);
            obj.CK = sparse(numel(obj.RemoveDOFs), numel(obj.KeepDOFs));
        end

        function [b, db] = getBCvalues(obj, t)
            if isa(obj.ValueDerivative, "function_handle")
               % Transient problem
               func = obj.Value(t);
               funcDer = obj.ValueDerivative(t);
               if isa(func, "function_handle")
                    % Spatially changing value:
                    b = sparse(obj.ParentElement.NumberDOF, 1);
                    b(obj.BoundarySpace.gnum) = obj.ParentElement.Length*int_f_v(obj.BoundarySpace, obj.BoundaryMesh, func);
                    b = b(obj.RemoveDOFs);
                    if nargout == 2
                        db = sparse(obj.ParentElement.NumberDOF, 1);
                        db(obj.BoundarySpace.gnum) = obj.ParentElement.Length*int_f_v(obj.BoundarySpace, obj.BoundaryMesh, funcDer);
                        db = db(obj.RemoveDOFs);
                    end
                else
                    % Spatially constant value:
                    b = func*obj.ConstRHS(obj.RemoveDOFs);
                    if nargout == 2
                        db = funcDer*obj.ConstRHS(obj.RemoveDOFs);
                    end
               end
            else
                % Static problem                
                if isa(obj.Value, "function_handle")
                    % Spatially changing value:
                    b = sparse(obj.ParentElement.NumberDOF, 1);
                    b(obj.BoundarySpace.gnum) = obj.ParentElement.Length*int_f_v(obj.BoundarySpace, obj.BoundaryMesh, obj.Value);
                    b = b(obj.RemoveDOFs);
                    if nargout == 2
                        db = obj.ValueDerivative*obj.ConstRHS(obj.RemoveDOFs);
                    end
                else
                    % Spatially constant value:
                    b = obj.Value*obj.ConstRHS(obj.RemoveDOFs);
                    if nargout == 2
                        db = obj.ValueDerivative*obj.ConstRHS(obj.RemoveDOFs);
                    end
                end
            end
        end
    end
end