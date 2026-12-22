% FEM_CouplingInterface_LIN: coupling interface that holds integrated sin/cos functions at the boundary 
% for coupling with the harmonic mortaring for linear motion in x direction
% 
% INPUT:
%
%   region:             the FEM_Region which is coupled
%   boundaryNumbers:    the boundary numbers of the region
%   nGaussPoints:       optional number of gauss points per mesh element
%
% OUTPUT:
%
%   obj:    FEM_CouplingInterface_LIN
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


classdef FEM_CouplingInterface_LIN < handle
    properties (Access = public)
        Region;                         % Region reference
        Boundaries;                     % Boundary numbers of region
        HarmonicsSin, HarmonicsCos;     % Used sin and cos values for coupling 
        HarmonicsAll;                   % Union of sin/cos for efficient translation evaluation
        CouplingIndices;                % Indices for used sin/cos harmonics in all harmonics
        InterfaceLength;                % Interface Length
        BoundarySpace;                  % 
        BoundaryMesh;                   % 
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
        function obj = FEM_CouplingInterface_LIN(region, boundaryNumbers, nGaussPoints)
            arguments
                region FEM_Region
                boundaryNumbers (1,:) double
                nGaussPoints = 20;
            end
            if isempty(nGaussPoints)
                nGaussPoints = 20;
            end
            obj.Region = region;
            obj.Boundaries = obj.Region.Boundaries(boundaryNumbers);
            obj.NumberBoundaryDOFs = numel(region.getBoundaryDOFs(boundaryNumbers));
            obj.generateSpacesAndMeshes(nGaussPoints);
        end

        function generateSpacesAndMeshes(obj, nGaussPoints)
            Triangles = obj.Region.Triangles(:, 1:end-1); % ignore region specifier
            obj.BoundaryMesh = MESH_2Dtri_bnd(obj.Region.Nodes, Triangles, obj.Boundaries.lines, "nGaussPoints", nGaussPoints);

            triangleNumbers = getFEMboundarySides(Triangles(:, 1:3), obj.Boundaries.lines(:, 1:2));
            obj.BoundarySpace = SPACE_2Dtri(obj.BoundaryMesh, Triangles(triangleNumbers,:));

            obj.InterfaceLength = int_Omega(obj.BoundaryMesh)*obj.Region.Symmetry;
            obj.Ypos = obj.BoundaryMesh.geo_map(2, 1, 1);

            % check that coupling boundary is at y=const.
            meshYpos = obj.BoundaryMesh.geo_map(2, :, :);
            if any(abs(meshYpos-obj.Ypos) > 1e-10)
                warning('FEM_CouplingInterface_LIN:Ypos', 'Ypos is not the same! \t Min Ypos: %.5f \t Max Ypos: %.5f \n', min(meshYpos, [], "all"), max(meshYpos, [], "all"));
            end
        end

        % function generateSpacesAndMeshes(obj)
        %     nodeY = obj.Region.Nodes(obj.Boundaries.dofs, 2);
        %     obj.Ypos = mean(nodeY);
        %     if any(abs(nodeY-obj.Ypos) > 1e-5)
        %         warning('FEM_CouplingInterface_LIN:Ypos', 'Nodes Ypos might not be the same! \t Min Ypos: %.5f \t Max Ypos: %.5f \n', min(nodeY), max(nodeY));
        %     end
        % 
        %     obj.InterfaceLength = 0;
        %     for iLine = 1:size(obj.Boundaries.lines, 1)
        %         % Length between two successive nodes
        %         L12 = vecnorm(obj.Region.Nodes(obj.Boundaries.lines(iLine, 2), :) - obj.Region.Nodes(obj.Boundaries.lines(iLine, 1), :));
        %         obj.InterfaceLength = obj.InterfaceLength + L12*obj.Region.Symmetry;
        %     end
        % end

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
            
            obj.CouplingMatrixFull = spalloc (obj.Region.NumberDOF, 2*numel(obj.HarmonicsAll), 2*numel(obj.HarmonicsAll)*numel(obj.BoundarySpace.gnum));
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 1:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, CosPhi);
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 2:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, SinPhi);
            
            obj.CouplingMatrixInit = obj.CouplingMatrixFull(:, obj.CouplingIndices);
            obj.setTranslation(obj.Translation);
        end
        
        % function generateCouplingMatrices(obj)
        %     nodes1 = obj.Boundaries.lines(:, 1);
        %     nodes2 = obj.Boundaries.lines(:, 2);
        %     px1 = obj.Region.Nodes(nodes1, 1);
        %     px2 = obj.Region.Nodes(nodes2, 1);
        %     x1 = min(px1, px2);
        %     x2 = max(px1, px2);
        % 
        %     % integration:
        %     nxl = obj.HarmonicsAll*2*pi/obj.InterfaceLength;
        %     N = numel(nxl);
        %     intN1sin_nt = (-nxl.*(x1-x2).*cos(nxl.*x2) + sin(nxl.*x1) - sin(nxl.*x2))./(nxl.^2.*(x1-x2));
        %     intN2sin_nt = (nxl.*(x1-x2).*cos(nxl.*x1) - sin(nxl.*x1) + sin(nxl.*x2))./(nxl.^2.*(x1-x2));
        %     intN1cos_nt = ((cos(nxl.*x1) - cos(nxl.*x2))./(x1-x2) + nxl.*sin(nxl.*x2))./(nxl.^2);
        %     intN2cos_nt = (nxl.*(x2-x1).*sin(nxl.*x1) - cos(nxl.*x1) + cos(nxl.*x2))./(nxl.^2.*(x1-x2));
        %     % correction for zero mode
        %     idxZero = find(obj.HarmonicsAll==0);
        %     if ~isempty(idxZero)
        %         intN1sin_nt(:, idxZero) = 0;
        %         intN2sin_nt(:, idxZero) = 0;
        %         intN1cos_nt(:, idxZero) = (x2-x1)/2;
        %         intN2cos_nt(:, idxZero) = (x2-x1)/2;
        %     end
        % 
        %     rows = [repmat(nodes1, N, 1); repmat(nodes2, N, 1); repmat(nodes1, N, 1); repmat(nodes2, N, 1)];
        %     nel = numel(nodes1);
        %     cols = [reshape(repmat(1:2:2*N, nel , 1), [], 1); ...
        %             reshape(repmat(1:2:2*N, nel , 1), [], 1); ...
        %             reshape(repmat(2:2:2*N, nel , 1), [], 1); ...
        %             reshape(repmat(2:2:2*N, nel , 1), [], 1)];
        %     vals = [reshape(intN1cos_nt, [], 1); reshape(intN2cos_nt, [], 1); ...
        %             reshape(intN1sin_nt, [], 1); reshape(intN2sin_nt, [], 1)]';
        %     obj.CouplingMatrixFull = sparse(rows, cols, vals, obj.Region.NumberDOF, 2*N);
        % 
        %     obj.CouplingMatrixInit = obj.CouplingMatrixFull(:, obj.CouplingIndices);
        %     obj.setTranslation(obj.Translation);
        % end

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

        function plotCouplingInterface(obj, col)
            if ~exist("color", "var")
                col = TUDa_getColor("9b");
            end
            lw = 2;
            for iBnd = 1:numel(obj.Boundaries)
                xvals = NaN(3*size(obj.Boundaries(iBnd).lines, 1), 2);
                yvals = NaN(3*size(obj.Boundaries(iBnd).lines, 1), 2);
                for iLine = 1:size(obj.Boundaries(iBnd).lines, 1)
                    xvals((iLine-1)*3+1, 1) = obj.Region.NodesPlot(obj.Boundaries(iBnd).lines(iLine, 1), 1);
                    xvals((iLine-1)*3+2, 1) = obj.Region.NodesPlot(obj.Boundaries(iBnd).lines(iLine, 2), 1);
                    yvals((iLine-1)*3+1, 1) = obj.Region.NodesPlot(obj.Boundaries(iBnd).lines(iLine, 1), 2);
                    yvals((iLine-1)*3+2, 1) = obj.Region.NodesPlot(obj.Boundaries(iBnd).lines(iLine, 2), 2);
                end
                patch('XData', xvals, 'YData', yvals, 'EdgeColor', col, 'LineWidth', lw);
            end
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