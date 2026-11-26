% CircuitInterface: internal coupling class for 2D field-circuit coupling. Generates the coupling vectors for stranded and
% solid conductirs
%
%   CircuitInterface = CircuitInterface(material, phaseDefinition, args);
%
% INPUT:
%
%   material:               material class which is coupled to a circuit
%   phaseDefinition         struct with "Regions" (containing the region numbers) and "Direction" (1/-1 for in/out)
%                           region numbers within a struct entry are connected in parallel, each struct entry is connected in
%                           series
%   args.NumberWindings     number of wires per connected phase
%   args.PlotColor          plot color if plotted in the geometry
%
% OUTPUT:
%
%   obj:    CircuitInterface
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

classdef CircuitInterface < handle
    properties (Access = public)
        ParentRegion;           % Region reference
        ParentMaterial;         % Material reference
        Phases;                 % Definition for phases, corresponding patches and direction
        NumberWindings;         % Number of turns
        Conductivity;           % Conductivity of conductor
        PlotColor;              % Color of winding plot
    end

    methods (Access = public)
        function obj = CircuitInterface(material, phaseDefinition, args)
            arguments
                material 
                phaseDefinition 
                args.NumberWindings = 1;
                args.PlotColor = [0, 0, 0];
            end
            obj.PlotColor = args.PlotColor;
            obj.ParentMaterial = material;
            obj.ParentRegion = material.Region;
            obj.NumberWindings = args.NumberWindings;
            obj.Conductivity = material.getConductivity();
            for iPhase = 1:numel(phaseDefinition)
                obj.Phases(iPhase).Regions = phaseDefinition(iPhase).Regions;
                obj.Phases(iPhase).Direction = phaseDefinition(iPhase).Direction;
                mesh = material.extractMeshSpace(obj.Phases(iPhase).Regions);
                obj.Phases(iPhase).Area = sum(mesh.jacdet.*mesh.quad_weights, "all");
                obj.Phases(iPhase).Conductance = obj.Conductivity*obj.Phases(iPhase).Area/obj.ParentRegion.Length;
            end
        end

        function X = getX(obj)
            X = zeros(obj.ParentMaterial.Space.ndof, 1);
            for iPhase = 1:numel(obj.Phases)
                phaseRegions = obj.Phases(iPhase).Regions;
                [submesh, subspace, subindices] = obj.ParentMaterial.extractMeshSpace(phaseRegions);
                p = obj.Phases(iPhase).Direction;
                X(subindices) = X(subindices) + p*obj.NumberWindings/obj.Phases(iPhase).Area*submesh.length*int_f_v(subspace, submesh);
            end
        end

        function Q = getQ(obj)
            Q = zeros(obj.ParentMaterial.Space.ndof, 1);
            if numel(obj.Phases) > 1
                error("TBD, a single conductor that goes through the region has yet to be implemented");
            end
            for iPhase = 1:numel(obj.Phases)
                phaseRegions = obj.Phases(iPhase).Regions;
                [submesh, subspace, subindices] = obj.ParentMaterial.extractMeshSpace(phaseRegions);
                p = obj.Phases(iPhase).Direction;
                Q(subindices) = Q(subindices) + p*obj.Conductivity*int_f_v(subspace, submesh);
            end
        end

        function Msigma = getMsigma(obj)
            Msigma = sparse(obj.ParentMaterial.Space.ndof, obj.ParentMaterial.Space.ndof);
            for iPhase = 1:numel(obj.Phases)
                phaseRegions = obj.Phases(iPhase).Regions;
                [submesh, subspace, subindices] = obj.ParentMaterial.extractMeshSpace(phaseRegions);
                Msigma(subindices, subindices) = Msigma(subindices, subindices) + submesh.length*obj.Conductivity*int_u_v(subspace, subspace, submesh);
            end
        end
        
        function plotWindingCurrent(obj, args)
            arguments
                obj 
                args.RadialPlot (1,1) logical = true;   % rotate with position
                args.PlotColor = obj.PlotColor;
                args.PlotAlpha = 1;
                args.LineWidth = 3;
                args.ShrinkScale = 3;
                args.SnapNearest (1,1) logical = false;
                args.Discretization = 100;
            end
            
            for iPhase = 1:numel(obj.Phases)
                Xmean = obj.ParentRegion.getRegionCenter(horzcat(obj.Phases(iPhase).Regions), args.SnapNearest);
                if args.RadialPlot
                    angle = atan2(Xmean(2), Xmean(1));
                else
                    angle = 0;
                end
                if obj.Phases(iPhase).Direction == 1
                    plotInCurrent(Xmean(1), Xmean(2), (obj.Phases(iPhase).Area/pi)^0.5/args.ShrinkScale, args.PlotColor, args.PlotAlpha, args.LineWidth, args.Discretization);
                else
                    plotOutCurrent(Xmean(1), Xmean(2), (obj.Phases(iPhase).Area/pi)^0.5/args.ShrinkScale, angle, args.PlotColor, args.PlotAlpha, args.LineWidth, args.Discretization);
                end
            end

            function plotInCurrent(x, y, r, plotColor, alpha, lineWidth, nLines)
                p = nsidedpoly(nLines, 'Center', [x y], 'Radius', r);
                p1 = nsidedpoly(nLines, 'Center', [x y], 'Radius', r/5);
                plot(p, 'FaceColor', 'white', 'EdgeColor', plotColor, 'FaceAlpha', alpha, 'LineWidth', lineWidth)
                plot(p1, 'FaceColor', plotColor, 'EdgeColor', plotColor, 'FaceAlpha', alpha)
            end

            function plotOutCurrent(x, y, r, rot, plotColor, alpha, lineWidth, nLines)
                p = nsidedpoly(nLines, 'Center', [x y], 'Radius', r);
                pts = [-r, -r, r, r; -r, r -r, r]/(2^0.5);
                R = [cos(rot), -sin(rot); sin(rot), cos(rot)];
                pts = R*pts;
                plot(p, 'FaceColor', 'white', 'EdgeColor', plotColor, 'FaceAlpha', alpha, 'LineWidth', lineWidth)
                plot(x + [pts(1, 1), pts(1, 4) ], y + [pts(2, 1), pts(2, 4) ], 'LineWidth', lineWidth, 'Color', plotColor)
                plot(x + [pts(1, 2), pts(1, 3) ], y + [pts(2, 2), pts(2, 3) ], 'LineWidth', lineWidth, 'Color', plotColor)
            end
        end
    end
end