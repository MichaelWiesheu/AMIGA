% FEM_CouplingInterface: coupling interface that holds integrated sin/cos functions at the boundary 
% for coupling with the harmonic mortaring / air gap element
% 
% INPUT:
%
%   region:             the FEM_Region which is coupled
%   boundaryNumbers:    the boundary numbers of the region
%   nGaussPoints:       optional number of gauss points per mesh element
%
% OUTPUT:
%
%   obj:    FEM_CouplingInterface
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


classdef FEM_CouplingInterface < handle
    properties (Access = public)
        Region;                         % Region reference
        Boundaries;                     % Boundary numbers of region
        HarmonicsSin, HarmonicsCos;     % Used sin and cos values for coupling 
        HarmonicsAll;                   % Union of sin/cos for efficient rotation evaluation
        CouplingIndices;                % Indices for used sin/cos harmonics in all harmonics
        Radius;                         % Radius of Coupling Interface
        ArcLength;                      % Interface Length
        BoundarySpace;                  % 
        BoundaryMesh;                   %      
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
        MaxwellStressMat
    end

    methods (Access = public)
        function obj = FEM_CouplingInterface(region, boundaryNumbers, nGaussPoints)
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
            nodeRadius = vecnorm(obj.Region.Nodes(obj.Boundaries.dofs, :), 2, 2);
            obj.Radius = mean(nodeRadius);
            if any(abs(nodeRadius-obj.Radius) > 1e-5)
                warning('FEM_CouplingInterface:Radius', 'Coupling Interface Warning: Nodes might not lie on a circle! \t Min Radius: %.5f \t Max Radius: %.5f \n', min(nodeRadius), max(nodeRadius));
            end

            Triangles = obj.Region.Triangles(:, 1:end-1); % ignore region specifier
            obj.BoundaryMesh = MESH_2Dtri_bnd(obj.Region.Nodes, Triangles, obj.Boundaries.lines, "nGaussPoints", nGaussPoints);

            triangleNumbers = getFEMboundarySides(Triangles(:, 1:3), obj.Boundaries.lines(:, 1:2));
            obj.BoundarySpace = SPACE_2Dtri(obj.BoundaryMesh, Triangles(triangleNumbers,:));

            obj.ArcLength = 0;
            for iLine = 1:size(obj.Boundaries.lines, 1)
                % Length between two successive nodes
                L12 = vecnorm(obj.Region.Nodes(obj.Boundaries.lines(iLine, 2), :) - obj.Region.Nodes(obj.Boundaries.lines(iLine, 1), :));
                % Projection to circle
                obj.ArcLength = obj.ArcLength + 2*obj.Radius*asin(L12/(2*obj.Radius));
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
            
            obj.CouplingMatrixFull = spalloc (obj.Region.NumberDOF, 2*numel(obj.HarmonicsAll), 2*numel(obj.HarmonicsAll)*numel(obj.BoundarySpace.gnum));
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 1:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, CosPhi);
            obj.CouplingMatrixFull(obj.BoundarySpace.gnum, 2:2:end) = int_fs_v (obj.BoundarySpace, obj.BoundaryMesh, SinPhi);
            
            obj.CouplingMatrixInit = obj.CouplingMatrixFull(:, obj.CouplingIndices);
            obj.setRotationAngle(obj.RotationAngle);
        end
        
        % function (obj)
            % 
            % nodes1 = obj.Boundaries.lines(:, 1);
            % nodes2 = obj.Boundaries.lines(:, 2);
            % t1 = atan2(obj.Region.Nodes(nodes1, 2), obj.Region.Nodes(nodes1, 1));
            % t2 = atan2(obj.Region.Nodes(nodes2, 2), obj.Region.Nodes(nodes2, 1));
            % theta1 = min(t1, t2);
            % theta2 = max(t1, t2);
            % % check for sign change at 180 degrees
            % idxSgnChange = theta2-theta1>pi;
            % if any(idxSgnChange)
            %     temp = theta1(idxSgnChange);
            %     theta1(idxSgnChange) = theta2(idxSgnChange);
            %     theta2(idxSgnChange) = temp+2*pi;
            % end
            % 
            % % integration:
            % n = obj.HarmonicsAll;
            % N = numel(n);
            % intN1sin_nt = (-n.*(theta1-theta2).*cos(n.*theta2) + sin(n.*theta1) - sin(n.*theta2))./(n.^2.*(theta1-theta2));
            % intN2sin_nt = (n.*(theta1-theta2).*cos(n.*theta1) - sin(n.*theta1) + sin(n.*theta2))./(n.^2.*(theta1-theta2));
            % intN1cos_nt = ((cos(n.*theta1) - cos(n.*theta2))./(theta1-theta2) + n.*sin(n.*theta2))./(n.^2);
            % intN2cos_nt = (n.*(theta2-theta1).*sin(n.*theta1) - cos(n.*theta1) + cos(n.*theta2))./(n.^2.*(theta1-theta2));
            % % correction for zero mode
            % idxZero = find(obj.HarmonicsAll==0);
            % if ~isempty(idxZero)
            %     intN1sin_nt(:, idxZero) = 0;
            %     intN2sin_nt(:, idxZero) = 0;
            %     intN1cos_nt(:, idxZero) = (theta2-theta1)/2;
            %     intN2cos_nt(:, idxZero) = (theta2-theta1)/2;
            % end
            % 
            % rows = [repmat(nodes1, N, 1); repmat(nodes2, N, 1); repmat(nodes1, N, 1); repmat(nodes2, N, 1)];
            % nel = numel(nodes1);
            % cols = [reshape(repmat(1:2:2*N, nel , 1), [], 1); ...
            %         reshape(repmat(1:2:2*N, nel , 1), [], 1); ...
            %         reshape(repmat(2:2:2*N, nel , 1), [], 1); ...
            %         reshape(repmat(2:2:2*N, nel , 1), [], 1)];
            % vals = [reshape(intN1cos_nt, [], 1); reshape(intN2cos_nt, [], 1); ...
            %         reshape(intN1sin_nt, [], 1); reshape(intN2sin_nt, [], 1)]'*obj.Radius;
            % obj.CouplingMatrixFull = sparse(rows, cols, vals, obj.Region.NumberDOF, 2*N);
        % 
        %     obj.CouplingMatrixInit = obj.CouplingMatrixFull(:, obj.CouplingIndices);
        %     obj.setRotationAngle(obj.RotationAngle);
        % end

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