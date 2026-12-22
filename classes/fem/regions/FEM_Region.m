% FEM_Region: equation system for triangular FEM which provides auxiliary methods for importing 
% geometries, plotting, etc.
% 
% INPUT:
%
%   Length:             2D out-of-plane length
%
%   args.Symmetry       symmetry factor for reduced geometries
%
% OUTPUT:
%
%   obj:    FEM_Region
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


classdef FEM_Region < EQS_System

    properties
        % domain definitions
        Length;                             % axial length
        Geometry;                           % parametrization of the mapping to the physical domain and derivatives
        Boundaries = struct("lines", {}, "dofs", {});   % boundary information
        Triangles; Nodes;
        NodesPlot;                          % (rotated) Nodes for plotting

        % computation of spaces and meshes
        Spaces, SpacesEval;                 % space stores the shape functions of discrete spaces
        Meshes, MeshesEval;                 % mesh stores partition of domain and quadrature rule
        NumberRegions;
        Symmetry;                           % Symmetry factor, 1 = full model

        Regions = struct('Name', {}, 'SubRegions', {}, 'Material', {});

        % plotting
        PlotTool;
        RotationAngle = 0;      % current rotation angle of geometry
        PlotAngle = 0;          % angle when geometry was last plotted, if ~=RotationAngle, update plot points
        Translation = 0, PlotTranslation = 0;      % current translation
        PlotValuesNeedUpdate = true;
    end

    methods (Abstract)
        generateSpaces(obj)
    end

    methods
        function obj = FEM_Region(Length, args)
            arguments
                Length (1,1) double = 1;
                args.Symmetry = 1;
            end
            obj.Length = Length;
            obj.Symmetry = args.Symmetry;
            obj.resetMaterials();
            obj.resetBoundaryConditions();
            obj.PlotTool = PLT_TriangularPattern();
        end

        function [G, H] = getBCmatrices(obj)
            [G, H] = getBCmatrices@EQS_Element(obj);
        end

        function [dofsR, dofsK] = getBCindices(obj)
            [dofsR, dofsK] = getBCindices@EQS_Element(obj);
        end

        function [b, db] = getBCvalues(obj, t)
            [b, db] = getBCvalues@EQS_Element(obj, t);
        end
            
        function generateMeshes(obj, length)
            for iRegion = 1:obj.NumberRegions
                obj.MeshesEval{iRegion} = MESH_2Dtri(obj.Nodes, obj.Geometry(iRegion).Triangles, "length", length);
                obj.Geometry(iRegion).Area = int_Omega(obj.MeshesEval{iRegion});
            end
        end

        function importSurface(obj, path, args)
            arguments
                obj
                path (1,1) string {mustHaveExtension(path, [".m", ".msh", ".ans"])};
                args.Scaling = 1; 
                args.Order = 1;
            end

            [~, ~, ext] = fileparts(path);
            if strcmp(ext, ".m")
                [nodes, triangles, lines] = readGMSH_m(path);
            elseif strcmp(ext, ".msh")
                [nodes, triangles, lines] = readGMSH_msh4(path);
            elseif strcmp(ext, ".ans")
                [nodes, triangles, lines] = readFEMM_ans(path);
            end

            if args.Order == 2 && size(triangles, 2) == 7
                warning('FEM_Region: Mesh is already order 2');
            elseif args.Order == 2 && size(triangles, 2) == 4
                [nodes, triangles, lines] = elevateMeshOrder2(nodes, triangles, lines);
            end

            obj.Nodes = nodes(:, 1:2)*args.Scaling;
            obj.Triangles = triangles;
            regionIndex = size(triangles, 2);
            lineIndex = size(lines, 2);

            % individual regions
            regionNumbers = unique(obj.Triangles(:, regionIndex));
            obj.NumberRegions = numel(regionNumbers);
            obj.resetMaterials();
            for iRegion = 1:obj.NumberRegions
                num = regionNumbers(iRegion);
                obj.Geometry(iRegion).Triangles = obj.Triangles(obj.Triangles(:, regionIndex) == num, 1:(regionIndex-1));
                obj.Regions(iRegion).SubRegions = iRegion;
            end
            obj.NumberDOF = size(obj.Nodes, 1);
            
            lineIDs = unique(lines(:, lineIndex));
            for iLine = 1:numel(lineIDs)
                lineID = lineIDs(iLine);
                obj.Boundaries(iLine).lines = lines(lines(:, lineIndex)==lineID, 1:lineIndex-1); 
                obj.Boundaries(iLine).dofs = unique(obj.Boundaries(iLine).lines);
                obj.Boundaries(iLine).PlotDimensions = [size(obj.Boundaries(iLine).lines, 1), 2]; % only edge points for plotting
            end

            obj.generateMeshes(obj.Length);
            obj.generateSpaces();
            obj.NodesPlot = obj.Nodes;

        end

        function resetMaterials(obj)
            obj.Klin = []; obj.Mlin = []; obj.Flin = [];
            for iRegion = 1:obj.NumberRegions
                obj.Regions(iRegion).Material = [];
            end
            obj.resetElements();
        end

        function setMaterial(obj, material, regions)
            arguments
                obj 
                material 
                regions (1,:) double;
            end
            if ~ismember(regions, 1:obj.NumberRegions)
                error('FEM_Region:NotValidRegion: Region number %i is not with %i number of regions', regions, obj.NumberRegions);
            end
            for reg = regions
                if ~isempty(obj.Regions(reg).Material)
                    error('IGA_Region:DuplicateMaterial: Region number %i has already set a material', reg);
                end
            end
            
            for reg = regions
                obj.Regions(reg).Material = material;
            end
            
            % add element manually
            obj.Elements(end+1).Element = material;

            obj.Elements(end).IndicesInt = [];
            obj.Elements(end).IndicesExt = material.Space.gnum';
            obj.Elements(end).Indices = [obj.Elements(end).IndicesExt, obj.Elements(end).IndicesInt];
        end

        function dofs = getBoundaryDOFs(obj, boundaryNumbers)
            dofs = [];
            for bnd = boundaryNumbers
                dofs = union(obj.Boundaries(bnd).dofs, dofs);
            end
        end

        function [leftDofs, rightDofs] = getBoundaryDOFsperiodic(obj, boundaryNumbersLeft, boundaryNumbersRight)
            assert(numel(boundaryNumbersLeft) == numel(boundaryNumbersRight), "Number of left and right sides must be the same!");
            leftDofs = [];
            rightDofs = [];
            % gather left and right nodes
            for iBnd = 1:numel(boundaryNumbersLeft)
                bndNr = boundaryNumbersLeft(iBnd);
                leftDofs = union(leftDofs, obj.Boundaries(bndNr).dofs);
            end
            for iBnd = 1:numel(boundaryNumbersRight)
                bndNr = boundaryNumbersRight(iBnd);
                rightDofs = union(rightDofs, obj.Boundaries(bndNr).dofs);
            end
            % sort by radial distance
            [~, indLeft] = sort(vecnorm(obj.Nodes(leftDofs, :), 2, 2));
            [~, indRight] = sort(vecnorm(obj.Nodes(rightDofs, :), 2, 2));
            leftDofs = leftDofs(indLeft);
            rightDofs = rightDofs(indRight);
        end

        function plotGeometry(obj, t, args)
            arguments
                obj
                t = 0;
                args.FigureName = "Geometry";
                args.ValueName = "Geometry";
                args.StoreName = "Geometry";
                args.EdgeColor = "none";
                args.LineWidth = 0.5;
            end
            obj.checkRotationUpdate(t);

            obj.plotRegions(t, "FigureName", args.FigureName, "ValueName", args.ValueName, "StoreName",args.StoreName, "edgeColor", args.EdgeColor, "lineWidth", args.LineWidth);
            obj.plotBoundary(t, "FigureName", args.FigureName, "ValueName", args.ValueName);
            daspect([1,1,1]);
            % axis equal
        end

        function plotRegions(obj, t, args)
            arguments
                obj
                t = 0;
                args.FigureName = "Geometry";
                args.ValueName = "Geometry";
                args.StoreName = "Geometry";
                args.edgeColor = "none";
                args.lineWidth = 0.5;
                args.FocusFigure (1,1) logical = true;
            end
            obj.checkRotationUpdate(t);

            obj.PlotTool.initializeColor(args.FigureName, args.ValueName, args.StoreName, obj.NumberRegions, args.FocusFigure);

            for iRegion = 1:obj.NumberRegions
                if isempty(obj.Regions(iRegion).Material)
                    col = "white";
                    alph = 1;
                    warning("FEM_Region:MaterialNotDefined: Material for region %i is not yet defined!", iRegion)
                else
                    col = obj.Regions(iRegion).Material.getPlotColor();
                    alph = obj.Regions(iRegion).Material.getPlotAlpha();
                end
                obj.PlotTool.setColor(args.FigureName, args.ValueName, args.StoreName, iRegion, "Faces", obj.Geometry(iRegion).Triangles(:,1:3), ...
                    "Vertices", obj.NodesPlot, "Color", col, "Alpha", alph);
            end
            obj.PlotTool.updateColor(args.FigureName, args.ValueName, args.StoreName, "EdgeColor", args.edgeColor, "LineWidth", args.lineWidth);
        end

        function plotNodes(obj, args)
            arguments
                obj 
                args.NodeNumbers = 1:obj.NumberDOF;
                args.PlotText (1,1) logical = false;
                args.Color = "black";
                args.MarkerSize = 15;
            end
            scatter(obj.NodesPlot(args.NodeNumbers, 1), obj.NodesPlot(args.NodeNumbers, 2), "filled", 'MarkerFaceColor', args.Color, 'SizeData', args.MarkerSize, Marker='o');
            if args.PlotText
                text(obj.NodesPlot(args.NodeNumbers, 1), obj.NodesPlot(args.NodeNumbers, 2), string(args.NodeNumbers), "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", 16);
            end
        end

        function subRegions = getRegionNumbers(obj, regionNumbers)
            subRegions = [];
            for reg = regionNumbers
                subRegions = [subRegions, obj.Regions(reg).SubRegions]; %#ok
            end
        end

        function plotBoundary(obj, t, args)
            arguments
                obj 
                t = 0;
                args.FigureName = "Geometry";
                args.ValueName = "Geometry";
                args.LineWidthBoundaries = 1.5;
                args.ColorBoundaries = "black";
                args.FocusFigure (1,1) logical = true;
            end
            obj.checkRotationUpdate(t);

            % plot boundaries
            obj.PlotTool.initializeLines(args.FigureName, args.ValueName, "Boundaries", vertcat(obj.Boundaries.PlotDimensions), args.FocusFigure);
            
            for iBnd = 1:numel(obj.Boundaries)
                xValues = [obj.NodesPlot(obj.Boundaries(iBnd).lines(:,1), 1), obj.NodesPlot(obj.Boundaries(iBnd).lines(:,2), 1)];
                yValues = [obj.NodesPlot(obj.Boundaries(iBnd).lines(:,1), 2), obj.NodesPlot(obj.Boundaries(iBnd).lines(:,2), 2)];
                obj.PlotTool.setLines(args.FigureName, args.ValueName, "Boundaries", iBnd, ...
                    "XData", xValues, "YData", yValues);
            end
            obj.PlotTool.updateLines(args.FigureName, args.ValueName, "Boundaries", "LineWidth", args.LineWidthBoundaries, "EdgeColor", args.ColorBoundaries);
        end

        function xCenter = getRegionCenter(obj, regionNumber, snapNearest)
            arguments
                obj 
                regionNumber 
                snapNearest (1,1) logical = false;  % true center (can be outside region) or snap to nearest patch center
            end
            
            regionNodeNumbers = unique(obj.Geometry(regionNumber).Triangles);
            regionNodes = obj.Nodes(regionNodeNumbers, :);
            regionMesh = MESH_2D(obj.MeshesEval(regionNumber));
            Area = sum(regionMesh.jacdet.*regionMesh.quad_weights, "all");
            xMean = 1/Area*sum(regionMesh.geo_map.*permute(regionMesh.jacdet, [3,1,2]).*permute(regionMesh.quad_weights, [3,1,2]), [2,3]);
            if snapNearest
                [~, indMinDist] = min(vecnorm(obj.Nodes(regionNodeNumbers,:)-xMean', 2, 2));
                xCenter = regionNodes(indMinDist, 1:2);
            else
                xCenter = xMean';
            end
            xCenter = xCenter*[cos(obj.RotationAngle), sin(obj.RotationAngle); -sin(obj.RotationAngle), cos(obj.RotationAngle)];
        end

        function checkPlotValues(obj)
            if obj.PlotValuesNeedUpdate
                obj.calculatePlotValues();
                obj.calculatePlotValuesVector();
            end
            obj.PlotValuesNeedUpdate = false;
        end

        function calculatePlotValues(obj)
            for iRegion = 1:obj.NumberRegions
                obj.Geometry(iRegion).PlotDimensions = [size(obj.Geometry(iRegion).Triangles, 1), 3];
                obj.Geometry(iRegion).PlotMeshScalar = MESH_2Dtri(obj.Nodes, obj.Geometry(iRegion).Triangles, "qw", [1;1;1], "qn", {[0,0,1],[0,1,0]});
                obj.Geometry(iRegion).PlotSpaceScalar = SPACE_2Dtri(obj.Geometry(iRegion).PlotMeshScalar, obj.Geometry(iRegion).Triangles);
            end
        end

        function calculatePlotValuesVector(obj, type)
            arguments
                obj 
                type {mustBeMember(type, ["center", "uniform"])} = "uniform";
            end
            if type == "uniform"
                obj.calculatePlotValuesVectorUniform();
            else
                obj.calculatePlotValuesVectorCenter();
            end
        end

        function calculatePlotValuesVectorCenter(obj)
            for iRegion = 1:obj.NumberRegions
                obj.Geometry(iRegion).PlotDimensionsVector = [size(obj.Geometry(iRegion).Triangles, 1), 1];
                obj.Geometry(iRegion).PlotMeshVector = MESH_2Dtri(obj.Nodes, obj.Geometry(iRegion).Triangles, "qw", 1, "qn", {0.5, 0.5});
                obj.Geometry(iRegion).PlotSpaceVector = SPACE_2Dtri(obj.Geometry(iRegion).PlotMeshVector, obj.Geometry(iRegion).Triangles);
            end
        end
        
        function calculatePlotValuesVectorUniform(obj, nVectors)
            arguments
                obj 
                nVectors = 1000; % approximate number of evaulation points
            end
            minVals = min(obj.Nodes, [], 1);
            maxVals = max(obj.Nodes, [], 1);
            xLength = maxVals(1) - minVals(1);
            yLength = maxVals(2) - minVals(2);
            if xLength > 10 || yLength > 10
                warning('FEM_Region: Your dimensions are larger than ten meter. Are you sure you did not forget a scaling factor when importing?');
            end
            nx = ceil(sqrt(nVectors*xLength/yLength));
            ny = ceil(sqrt(nVectors*yLength/xLength));
            x = linspace(minVals(1) + xLength/(2*nx), maxVals(1) - xLength/(2*nx), nx);
            y = linspace(minVals(2) + yLength/(2*ny), maxVals(2) - yLength/(2*ny), ny);
            % physical evaluation points
            [px, py] = meshgrid(x,y);
            px = reshape(px, [], 1);
            py = reshape(py, [], 1);
            points = [px,py]';
            % find inversely the correct region
            for iRegion = 1:obj.NumberRegions
                points_params = obj.MeshesEval{iRegion}.map_inv(points);
                px_param = points_params(1,:);
                py_param = points_params(2,:);
                % indices where parametric point lies inside parametric triangle
                ind = find((px_param >= 0) & (py_param>= 0) & (px_param + py_param <= 1));
                npts = size(points_params, 2);
                nel = size(points_params, 3);
                [indp, indel] = ind2sub([npts, nel], ind);
            
                elementTriangles = obj.Geometry(iRegion).Triangles(indel, :);
            
                plotMesh = MESH_2Dtri(obj.Nodes, elementTriangles, "DegreeQuadrature", 0);
                % overwrite parametric and physical mapping
                plotMesh.geo_map = permute(points(:, indp), [1,3,2]);
                plotMesh.quad_nodes = permute([px_param(ind); py_param(ind)], [1,3,2]);
                plotSpace = SPACE_2Dtri(plotMesh, elementTriangles);

                obj.Geometry(iRegion).PlotMeshVector = plotMesh;
                obj.Geometry(iRegion).PlotSpaceVector = plotSpace;
                obj.Geometry(iRegion).PlotDimensionsVector = [size(elementTriangles, 1), 1];
            end
        end
        
        function plotRegionNumbers(obj, args)
            arguments
                obj 
                args.FontSize = 14;
                args.Color = "black";
                args.RegionNumbers (1,:) double = 1:obj.NumberRegions;
                args.SnapNearest (1,1) logical = false;  % true center (can be outside region) or snap to nearest patch center
            end
            obj.checkRotationUpdate();
            xmidRegions = zeros(2, numel(args.RegionNumbers));
            for iRegion = 1:numel(args.RegionNumbers)
                xmidRegions(:, iRegion) = obj.getRegionCenter(args.RegionNumbers(iRegion), args.SnapNearest);
            end
            text(xmidRegions(1,:), xmidRegions(2,:), string(args.RegionNumbers), "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", args.FontSize, "Color", args.Color);
        end

        function plotBoundaryNumbers(obj, args)
            arguments
                obj 
                args.FontSize = 14;
                args.Color = "black";
            end
            obj.checkRotationUpdate();
            pos = zeros(numel(obj.Boundaries), 2);
            for iBnd = 1:numel(obj.Boundaries)
                nodePos = obj.NodesPlot(obj.Boundaries(iBnd).dofs, 1:2);
                meanPos = mean(nodePos, 1);
                [~, indMinDist] = min(vecnorm(nodePos-meanPos, 2, 2));
                pos(iBnd, :) = nodePos(indMinDist, 1:2);
            end
             text(pos(:,1), pos(:,2), string(1:numel(obj.Boundaries)), "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", args.FontSize, "Color", args.Color);
        end

        function plotBoundaryConditions(obj, t, FigureName, ValueName, args)
            arguments
                obj 
                t = 0;
                FigureName = "Geometry";
                ValueName = FigureName;
                args.LineWidthBoundaries = 1.5;
                args.FocusFigure (1,1) logical = true;
            end
            obj.checkRotationUpdate(t);
                        
            for iBC = 1:numel(obj.BoundaryConditions)
                checkBC = obj.BoundaryConditions(iBC).BoundaryCondition;
                if isprop(checkBC, "BoundaryNumbers")
                    col = checkBC.getPlotColor();
                    bndName = "BC"+iBC;
                    obj.PlotTool.initializeLines(FigureName, ValueName, bndName, vertcat(obj.Boundaries(checkBC.BoundaryNumbers).PlotDimensions), args.FocusFigure);
                    
                    for iBnd =  1:numel(checkBC.BoundaryNumbers)
                        bndNr = checkBC.BoundaryNumbers(iBnd);
                        xValues = [obj.NodesPlot(obj.Boundaries(bndNr).lines(:,1), 1), obj.NodesPlot(obj.Boundaries(bndNr).lines(:,2), 1)];
                        yValues = [obj.NodesPlot(obj.Boundaries(bndNr).lines(:,1), 2), obj.NodesPlot(obj.Boundaries(bndNr).lines(:,2), 2)];
                        obj.PlotTool.setLines(FigureName, ValueName, bndName, iBnd, "XData", xValues, "YData", yValues);
                    end
                    obj.PlotTool.updateLines(FigureName, ValueName, bndName, "LineWidth", args.LineWidthBoundaries, "EdgeColor", col);
                end
            end
        end

        function checkRotationUpdate(obj, t)
            if exist("t", "var") && isfield(obj.Solution, "RotationAngle") && ~isscalar(obj.Solution.RotationAngle)
                obj.RotationAngle = interp1(obj.Solution.Time, obj.Solution.RotationAngle, t);
            end
            if obj.RotationAngle ~= obj.PlotAngle
                obj.PlotAngle = obj.RotationAngle;
                obj.NodesPlot = obj.Nodes*[cos(obj.PlotAngle), sin(obj.PlotAngle); -sin(obj.PlotAngle), cos(obj.PlotAngle)];
            end
            if exist("t", "var") && isfield(obj.Solution, "Translation") && ~isscalar(obj.Solution.Translation)
                obj.Translation = interp1(obj.Solution.Time, obj.Solution.Translation, t);
            end
            if obj.Translation ~= obj.PlotTranslation
                obj.PlotTranslation = obj.Translation;
                obj.NodesPlot(:,1) = obj.Nodes(:,1) + obj.Translation;
            end
        end
    end
end
