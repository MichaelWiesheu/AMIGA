% IGA_CouplingInterface: coupling interface that holds integrated sin/cos functions at the boundary 
% for coupling with the harmonic mortaring / air gap element
% 
% INPUT:
%
%   region:             the IGA_Region which is coupled
%   boundaryNumbers:    the boundary numbers of the region
%   nGaussPoints:       optional number of gauss points per mesh element
%
% OUTPUT:
%
%   obj:    IGA_CouplingInterface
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


classdef IGA_CouplingInterface < handle
    properties (Access = public)
        Region;                         % Region reference
        PatchBoundaries;                % Boundary numbers of region
        HarmonicsSin, HarmonicsCos;     % Used sin and cos values for coupling 
        HarmonicsAll;                   % Union of sin/cos for efficient rotation evaluation
        CouplingIndices;                % Indices for used sin/cos harmonics in all harmonics
        Radius;                         % Radius of Coupling Interface
        ArcLength;                      % Interface ArcLength
        BoundarySpace;                  % Combined space for all functions
        BoundaryMesh;                   % Combined mesh for all meshes
        NumberBoundaryDOFs;             % Number of FEM dofs that are coupled

        CouplingMatrixFull;             % Unrotated Matrix of all sin/cos/sin/cos... harmonics
        CouplingMatrixInit;             % Unrotated Matrix of used sin/cos harmonics
        CouplingMatrix;                 % Rotated   Matrix of used sin/cos harmonics
        CouplingMatrixDer;              % Derivative of CouplingMatrix w.r.t rotation angle
        CouplingMatrixDer2;             % Second derivative of CouplingMatrix w.r.t rotation angle

        RotationAngle = 0;              % Angle shift for evaluation
        RotationMatrix;                 % Matrix to gain CouplingMatrix from CouplingMatrixInit
        RotationMatrixDer;              % Derivative of RotationMatrix w.r.t rotation angle
        RotationMatrixDer2;             % Second derivative of RotationMatrix w.r.t rotation angle
        MaxwellStressMat;
    end

    methods (Access = public)
        function obj = IGA_CouplingInterface(region, boundaryNumbers, nGaussPoints)
            arguments
                region IGA_Region
                boundaryNumbers (1,:) double
                nGaussPoints = region.DegreeQuadrature*10
            end
            if isempty(nGaussPoints)
                nGaussPoints = region.DegreeQuadrature*10;
            end
            obj.Region = region;
            obj.PatchBoundaries = boundaryNumbers;
            obj.NumberBoundaryDOFs = numel(region.getBoundaryDOFs(boundaryNumbers));

            obj.generateSpacesAndMeshes(nGaussPoints);
        end

        function generateSpacesAndMeshes(obj, nGaussNodes)
            patches = vertcat(obj.Region.PatchBoundaries(obj.PatchBoundaries).patches);
            MeshesEval = cell(numel(patches), 1);
            SpacesEval = cell(numel(patches), 1);
            for iBnd = 1:numel(obj.PatchBoundaries)
                patch = obj.Region.PatchBoundaries(obj.PatchBoundaries(iBnd)).patches;
                side = obj.Region.PatchBoundaries(obj.PatchBoundaries(iBnd)).faces;
                
                if ~exist("nGaussNodes", "var")
                    % use quadrature rule of region:
                    MeshesEval{iBnd} = msh_eval_boundary_side(obj.Region.Meshes.msh_patch{patch}, side);
                    msh_side_int = msh_boundary_side_from_interior(obj.Region.Meshes.msh_patch{patch}, side);
                else
                    % Recalculate if different quadrature is wanted on interface
                    [~, zeta] = kntrefine (obj.Region.Geometry(patch).nurbs.knots, obj.Region.SubdivisionsPatches-1, obj.Region.FormFunctionDegree, obj.Region.FormFunctionDegree - 1);
                    rule      = msh_gauss_nodes (nGaussNodes);
                    [qn, qw]  = msh_set_quad_nodes (zeta, rule);
                    mesh = msh_cartesian (zeta, qn, qw, obj.Region.Geometry(patch));
                    MeshesEval{iBnd} = msh_eval_boundary_side(mesh, side);
                    msh_side_int = msh_boundary_side_from_interior(mesh, side);
                end
                space = obj.Region.Spaces.sp_patch{patch}.constructor(msh_side_int);
                SpacesEval{iBnd} = sp_precompute(space, msh_side_int, 'value', true, 'gradient', true);
            end
            obj.BoundaryMesh = MESH_2D(MeshesEval);
            obj.BoundarySpace = SPACE_2D(SpacesEval, obj.Region.Spaces.gnum(patches), obj.Region.Spaces.ncomp);
            
            obj.ArcLength = int_Omega(obj.BoundaryMesh);
            obj.Radius = squeeze((obj.BoundaryMesh.geo_map(1, 1, 1).^2 + obj.BoundaryMesh.geo_map(2, 1, 1).^2).^0.5);

            % check that coupling boundary is a circle
            meshRadius = (obj.BoundaryMesh.geo_map(1, :, :).^2 + obj.BoundaryMesh.geo_map(2, :, :).^2).^0.5;
            if any(abs(meshRadius-obj.Radius) > 1e-10)
                warning('IGA_CouplingInterface:Radius', 'Coupling Interface Warning: Nodes might not lie on a circle! \t Min Radius: %.5f \t Max Radius: %.5f \n', min(meshRadius, [], "all"), max(meshRadius, [], "all"));
            end
        end

        function setHarmonics(obj, cosValues, sinValues)
            obj.HarmonicsCos = reshape(unique(cosValues), 1, []);
            obj.HarmonicsSin = reshape(unique(sinValues), 1, []);
            obj.HarmonicsAll = union(obj.HarmonicsCos, obj.HarmonicsSin);

            [~, indexCos, ~] = intersect(obj.HarmonicsAll, obj.HarmonicsCos);
            [~, indexSin, ~] = intersect(obj.HarmonicsAll, obj.HarmonicsSin);
            obj.CouplingIndices = union(2*indexCos-1, 2*indexSin);
            obj.generateCouplingMatrices();
        end
        
        function generateCouplingMatrices(obj)
            % define array functions for all harmonics
            CosPhi =  @(x, y) cos(reshape(obj.HarmonicsAll, [], 1).* atan2 (reshape(y, [1, size(y)]), reshape(x, [1, size(x)])));
            SinPhi =  @(x, y) sin(reshape(obj.HarmonicsAll, [], 1).* atan2 (reshape(y, [1, size(y)]), reshape(x, [1, size(x)])));
            
            obj.CouplingMatrixFull = spalloc (obj.Region.NumberDOF, 2*numel(obj.HarmonicsAll), 2*numel(obj.HarmonicsAll)*numel(obj.Region.getBoundaryDOFs(obj.PatchBoundaries)));
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 1:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, CosPhi);
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 2:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, SinPhi);
            
            obj.CouplingMatrixInit = obj.CouplingMatrixFull(:, obj.CouplingIndices);
            obj.setRotationAngle(obj.RotationAngle);
        end

        function setRotationAngle(obj, angleRad)
            obj.RotationAngle = angleRad;

            nHarm = numel(obj.HarmonicsAll);
            rows = [1:2:nHarm*2, 1:2:nHarm*2, 2:2:nHarm*2, 2:2:nHarm*2];
            cols = [1:2:nHarm*2, 2:2:nHarm*2, 1:2:nHarm*2, 2:2:nHarm*2];
            vals = [cos(obj.HarmonicsAll.*obj.RotationAngle), sin(obj.HarmonicsAll.*obj.RotationAngle), ...
                    -sin(obj.HarmonicsAll.*obj.RotationAngle), cos(obj.HarmonicsAll.*obj.RotationAngle)];
            R = sparse(rows, cols, vals, 2*nHarm, 2*nHarm);

            valsDer = [-obj.HarmonicsAll.*sin(obj.HarmonicsAll.*obj.RotationAngle), obj.HarmonicsAll.*cos(obj.HarmonicsAll.*obj.RotationAngle), ...
                       -obj.HarmonicsAll.*cos(obj.HarmonicsAll.*obj.RotationAngle), -obj.HarmonicsAll.*sin(obj.HarmonicsAll.*obj.RotationAngle)];
            Rder = sparse(rows, cols, valsDer, 2*nHarm, 2*nHarm);

            valsDer2 = [-obj.HarmonicsAll.^2.*cos(obj.HarmonicsAll.*obj.RotationAngle), -obj.HarmonicsAll.^2.*sin(obj.HarmonicsAll.*obj.RotationAngle), ...
                         obj.HarmonicsAll.^2.*sin(obj.HarmonicsAll.*obj.RotationAngle), -obj.HarmonicsAll.^2.*cos(obj.HarmonicsAll.*obj.RotationAngle)];
            Rder2 = sparse(rows, cols, valsDer2, 2*nHarm, 2*nHarm);

            obj.RotationMatrix = R(obj.CouplingIndices, obj.CouplingIndices);
            obj.RotationMatrixDer = Rder(obj.CouplingIndices, obj.CouplingIndices);
            obj.RotationMatrixDer2 = Rder2(obj.CouplingIndices, obj.CouplingIndices);

            obj.CouplingMatrix = obj.CouplingMatrixFull*R(:, obj.CouplingIndices);
            obj.CouplingMatrixDer = obj.CouplingMatrixFull*Rder(:, obj.CouplingIndices);
            obj.CouplingMatrixDer2 = obj.CouplingMatrixFull*Rder2(:, obj.CouplingIndices);
        end

        function plotCouplingInterface(obj, args)
            arguments
                obj 
                args.Color = TUDa_getColor("9b");
                args.LineWidth = 2;
            end
            for iBnd = obj.PatchBoundaries
                plot(obj.Region.PatchBoundaries(iBnd).PlotPoints{1}, obj.Region.PatchBoundaries(iBnd).PlotPoints{2}, "Color", args.Color, "LineWidth", args.LineWidth);
            end
        end

        function ControlPoints = getCouplingControlPoints(obj)
            AllControlPoints = obj.Region.getControlPoints();
            dofs = [];
            for bnd = obj.PatchBoundaries
                localDOFS = obj.Region.SpacesGeo.boundary.gnum{bnd};
                globalDOFS = obj.Region.SpacesGeo.boundary.dofs(localDOFS);
                dofs = union(dofs, globalDOFS);
            end
            ControlPoints = AllControlPoints(dofs, :);
        end

        function T = calcTorqueMaxwellStress(obj)
            spu = obj.BoundarySpace;
            msh = obj.BoundaryMesh;
            L = obj.Region.Length;
            R = obj.Radius;
            a = obj.Region.Solution.Values;
            nu0 = 1/(4*pi*1e-7);
            if isempty(obj.MaxwellStressMat)
                obj.MaxwellStressMat = -L*nu0*R*int_gradNi_n_gradNj_nbot(spu, spu, msh);
            end
            T = zeros(size(a, 2));
            for iT = 1:size(a, 2)
                ai = a(spu.gnum, :);
                T(iT) = obj.Region.Symmetry*ai'*obj.MaxwellStressMat*ai;
            end
        end
    end
end