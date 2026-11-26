% IGA_BCdirichlet: specific IGA implementation for weak Dirichlet boundary conditions
%
% INPUT:
%
%   region:                 the IGA_Region the boundary condition is applied to
%   boundaryNumbers:        the boundary numbers the boundary condition is applied to
%
%   args.Value:             optional function for non-homogeneous Dirichlet conditions, depending on space and/or time, 
%                           see below
%   args.ValueDerivative:   optional derivative function for non-homogeneous Dirichlet conditions, depending on space 
%                           and/or time, see below
%
% OUTPUT:
%
%   obj:    IGA_BCdirichlet
%
% See also: BC_Dirichlet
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
                boundaryNumbers (1,:) double
                % for transient problems, derivative needs to be given: 
                % Value = @(t) @(x,y) function of size x, depending of t, x, y
                % DerValue = @(t) @(x,y) function of size x, depending of t, x, y
                % for static problems:
                % Value = @(x,y) function of size x
                % Value = const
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