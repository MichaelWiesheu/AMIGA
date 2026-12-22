% FEM_BCdirichlet: specific FEM implementation for weak Dirichlet boundary conditions
%
% INPUT:
%
%   region:                 the FEM_Region the boundary condition is applied to
%   boundaryNumbers:        the boundary numbers the boundary condition is applied to
%
%   args.Value:             optional function for non-homogeneous Dirichlet conditions, depending on space and/or time, 
%                           see below
%   args.ValueDerivative:   optional derivative function for non-homogeneous Dirichlet conditions, depending on space 
%                           and/or time, see below
%
% OUTPUT:
%
%   obj:    FEM_BCdirichlet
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


classdef FEM_BCdirichlet < FEM_BC & BC_Dirichlet
    properties (Access = public)
        BoundarySpace;                  % Combined space for all functions
        BoundaryMesh;                   % Combined mesh for all meshes
        ConstRHS;                       % int(f*v) for constant f to avoid multiple evaluations
    end

    methods (Access = public)
        function obj = FEM_BCdirichlet(parentElement, boundaryNumbers, args)
            arguments
                parentElement FEM_Region;
                boundaryNumbers (1,:) double
                args.Value = 0;
                args.DerValue = 0;
            end
            dDOFs = parentElement.getBoundaryDOFs(boundaryNumbers);

            obj@BC_Dirichlet(parentElement, dDOFs, "Value", args.Value, "DerValue", args.DerValue);
            obj.PlotColor = TUDa_getColor("2b");
            obj.BoundaryNumbers = boundaryNumbers;

            bondaryLines = vertcat(parentElement.Boundaries(boundaryNumbers).lines);
            triangles = parentElement.Triangles(:, 1:end-1); % ignore region specifier
            obj.BoundaryMesh = MESH_2Dtri_bnd(parentElement.Nodes, triangles, bondaryLines);

            triangleNumbers = getFEMboundarySides(triangles(:, 1:3), bondaryLines(:, 1:2));
            obj.BoundarySpace = SPACE_2Dtri(obj.BoundaryMesh, triangles(triangleNumbers,:));

            % general projection matrix
            M = sparse(parentElement.NumberDOF, parentElement.NumberDOF);
            M(obj.BoundarySpace.gnum, obj.BoundarySpace.gnum) = parentElement.Length*int_u_v(obj.BoundarySpace, obj.BoundarySpace, obj.BoundaryMesh);

            obj.ConstRHS = sparse(parentElement.NumberDOF, 1);       
            obj.ConstRHS(obj.BoundarySpace.gnum) = parentElement.Length*int_f_v(obj.BoundarySpace, obj.BoundaryMesh);

            obj.CR = M(obj.RemoveDOFs, obj.RemoveDOFs);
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