% IGA_CouplingInterface_LIN: coupling interface that holds integrated sin/cos functions at the boundary 
% for coupling with the harmonic mortaring for linear motion in x direction
% 
% INPUT:
%
%   region:             the IGA_Region which is coupled
%   boundaryNumbers:    the boundary numbers of the region
%   nGaussPoints:       optional number of gauss points per mesh element
%
% OUTPUT:
%
%   obj:    IGA_CouplingInterface_LIN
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


classdef IGA_CouplingInterface_LIN < handle
    properties (Access = public)
        Region;                         % Region reference
        PatchBoundaries;                % Boundary numbers of region
        HarmonicsSin, HarmonicsCos;     % Used sin and cos values for coupling 
        HarmonicsAll;                   % Union of sin/cos for efficient translation evaluation
        CouplingIndices;                % Indices for used sin/cos harmonics in all harmonics
        InterfaceLength;                % Interface Length
        BoundarySpace;                  % Combined space for all functions
        BoundaryMesh;                   % Combined mesh for all meshes
        NumberBoundaryDOFs;             % Number of FEM dofs that are coupled
        Ypos

        CouplingMatrixFull;             % Unrotated Matrix of all sin/cos/sin/cos... harmonics
        CouplingMatrixInit;             % Unrotated Matrix of used sin/cos harmonics
        CouplingMatrix;                 % Rotated   Matrix of used sin/cos harmonics
        CouplingMatrixDer;              % Derivative of CouplingMatrix w.r.t translation
        CouplingMatrixDer2;             % Second derivative of CouplingMatrix w.r.t translation

        Translation = 0;                % translation shift for evaluation
        TranslationMatrix;              % Matrix to gain CouplingMatrix from CouplingMatrixInit
        TranslationMatrixDer;           % Derivative of TranslationMatrix w.r.t translation
        TranslationMatrixDer2;          % Second derivative of TranslationMatrix w.r.t translation
        MaxwellStressMat;
    end

    methods (Access = public)
        function obj = IGA_CouplingInterface_LIN(region, boundaryNumbers, nGaussPoints)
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
            
            obj.InterfaceLength = int_Omega(obj.BoundaryMesh)*obj.Region.Symmetry;
            obj.Ypos = obj.BoundaryMesh.geo_map(2, 1, 1);

            % check that coupling boundary is at y=const.
            meshYpos = obj.BoundaryMesh.geo_map(2, :, :);
            if any(abs(meshYpos-obj.Ypos) > 1e-10)
                warning('IGA_CouplingInterface_LIN:Ypos', 'Ypos is not the same! \t Min Ypos: %.5f \t Max Ypos: %.5f \n', min(meshYpos, [], "all"), max(meshYpos, [], "all"));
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
            CosPhi =  @(x, y) cos(reshape(obj.HarmonicsAll, [], 1).* 2*pi/obj.InterfaceLength.*reshape(x, [1, size(x)]));
            SinPhi =  @(x, y) sin(reshape(obj.HarmonicsAll, [], 1).* 2*pi/obj.InterfaceLength.*reshape(x, [1, size(x)]));
            
            obj.CouplingMatrixFull = spalloc (obj.Region.NumberDOF, 2*numel(obj.HarmonicsAll), 2*numel(obj.HarmonicsAll)*numel(obj.Region.getBoundaryDOFs(obj.PatchBoundaries)));
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 1:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, CosPhi);
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 2:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, SinPhi);
            
            obj.CouplingMatrixInit = obj.CouplingMatrixFull(:, obj.CouplingIndices);
            obj.setTranslation(obj.Translation);
        end

        function setTranslation(obj, translation)
            obj.Translation = translation;

            nHarm = numel(obj.HarmonicsAll);
            nxl = obj.HarmonicsAll*2*pi/obj.InterfaceLength;
            rows = [1:2:nHarm*2, 1:2:nHarm*2, 2:2:nHarm*2, 2:2:nHarm*2];
            cols = [1:2:nHarm*2, 2:2:nHarm*2, 1:2:nHarm*2, 2:2:nHarm*2];
            vals = [cos(nxl.*obj.Translation), sin(nxl.*obj.Translation), ...
                    -sin(nxl.*obj.Translation), cos(nxl.*obj.Translation)];
            R = sparse(rows, cols, vals, 2*nHarm, 2*nHarm);

            valsDer = [-nxl.*sin(nxl.*obj.Translation), nxl.*cos(nxl.*obj.Translation), ...
                       -nxl.*cos(nxl.*obj.Translation), -nxl.*sin(nxl.*obj.Translation)];
            Rder = sparse(rows, cols, valsDer, 2*nHarm, 2*nHarm);

            valsDer2 = [-nxl.^2.*cos(nxl.*obj.Translation), -nxl.^2.*sin(nxl.*obj.Translation), ...
                         nxl.^2.*sin(nxl.*obj.Translation), -nxl.^2.*cos(nxl.*obj.Translation)];
            Rder2 = sparse(rows, cols, valsDer2, 2*nHarm, 2*nHarm);

            obj.TranslationMatrix = R(obj.CouplingIndices, obj.CouplingIndices);
            obj.TranslationMatrixDer = Rder(obj.CouplingIndices, obj.CouplingIndices);
            obj.TranslationMatrixDer2 = Rder2(obj.CouplingIndices, obj.CouplingIndices);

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

        function F = calcForceMaxwellStress(obj)
            spu = obj.BoundarySpace;
            msh = obj.BoundaryMesh;
            L = obj.Region.Length;
            a = obj.Region.Solution.Values;
            nu0 = 1/(4*pi*1e-7);
            if isempty(obj.MaxwellStressMat)
                obj.MaxwellStressMat = -L*nu0*int_gradNi_n_gradNj_nbot(spu, spu, msh);
            end
            F = zeros(size(a, 2));
            for iT = 1:size(a, 2)
                ai = a(spu.gnum, :);
                F(iT) = obj.Region.Symmetry*ai'*obj.MaxwellStressMat*ai;
            end
        end
    end
end