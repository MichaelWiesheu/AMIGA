% IGA_Region_OPT: extension of IGA_Region for optimization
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


classdef IGA_Region_OPT < OPT_System & IGA_Region

    properties (Access=public)
        OptimizationControlPoints;
        GeometryFunction;
        StandardParameters;
        GeometryConstraintFunction; GeometryConstraintName; 
        dCdP;
        % lastx;
    end

    methods
        function obj = IGA_Region_OPT()
            
        end

        function setGeometryFunction(obj, geometryFunction, standardParameters)
            arguments
                obj 
                geometryFunction 
                standardParameters struct = struct("preview", false);
            end
            standardParameters = namedargs2cell(standardParameters);
            obj.GeometryFunction = geometryFunction;
            [~,~,~, obj.StandardParameters] = geometryFunction(standardParameters{:});
        end

        function optimizationUpdate(obj, x)
            arguments
                obj 
                x (:,1) double;
                % args.FixNURBSWeights (1,1) logical = true;
            end
            % check if model is already up to date
            if ~isempty(obj.lastx) && all(x == obj.lastx)
                return
            end
            % reset precalculated linear matrices for new designs
            obj.Klin = [];
            obj.Flin = [];

            if ~isempty(obj.GeometryFunction)
                params = obj.StandardParameters;
                % find which parameters are actually used by the geometry function
                geoNames = fieldnames(obj.StandardParameters);
                for iParam = 1:numel(obj.OptimizationParameters)
                    if any(obj.OptimizationParameters(iParam).NameMap == geoNames)
                        ind = obj.OptimizationParameters(iParam).Index;
                        params.(obj.OptimizationParameters(iParam).NameMap)(ind) = x(iParam);
                    end
                end
                unpackedParams = namedargs2cell(params);
                warning('off', 'geopdes:nrbmultipatch')
                [srf, regions, boundaries] = obj.GeometryFunction(unpackedParams{:});
    
                % Update surface for optimization control points
                ControlPointsUpdate = zeros(size(obj.ControlPoints));
                for iPatch  = 1:obj.SpacesGeo.npatch
                    ind_loc = obj.SpacesGeo.gnum{iPatch};
                    ControlPointsUpdate(ind_loc, 1) = reshape(srf(iPatch).coefs(1, :, :, :)./srf(iPatch).coefs(4, :, :, :), [], 1);
                    ControlPointsUpdate(ind_loc, 2) = reshape(srf(iPatch).coefs(2, :, :, :)./srf(iPatch).coefs(4, :, :, :), [], 1);
                    ControlPointsUpdate(ind_loc, 3) = reshape(srf(iPatch).coefs(3, :, :, :)./srf(iPatch).coefs(4, :, :, :), [], 1);
                    ControlPointsUpdate(ind_loc, 4) = reshape(srf(iPatch).coefs(4, :, :, :), [], 1);
                end
                % Apply control point offsets
                for iCtrlPntOffsets = 1:numel(obj.OptimizationControlPoints)
                    paramNr = findStructName(obj.OptimizationParameters, obj.OptimizationControlPoints(iCtrlPntOffsets).Name);
                    dim = obj.OptimizationControlPoints(iCtrlPntOffsets).Dimension;
                    for iCtrlPnt = 1:numel(obj.OptimizationControlPoints(iCtrlPntOffsets).Numbers)
                        CtrlPntNr = obj.OptimizationControlPoints(iCtrlPntOffsets).Numbers(iCtrlPnt);
                        if dim == "x"
                            ControlPointsUpdate(CtrlPntNr, 1) = ControlPointsUpdate(CtrlPntNr, 1) + x(paramNr);
                        elseif dim == "y"
                            ControlPointsUpdate(CtrlPntNr, 2) = ControlPointsUpdate(CtrlPntNr, 2) + x(paramNr);
                        elseif dim == "r"
                            angle = obj.OptimizationControlPoints(iCtrlPntOffsets).Angles(iCtrlPnt);
                            ControlPointsUpdate(CtrlPntNr, 1) = ControlPointsUpdate(CtrlPntNr, 1) + cos(angle)*x(paramNr);
                            ControlPointsUpdate(CtrlPntNr, 2) = ControlPointsUpdate(CtrlPntNr, 2) + sin(angle)*x(paramNr);
                        end
                    end
                end
                % check if evaluated first time
                if isempty(obj.dCdP)
                    obj.updatedCdP(x);
                end
            
                % only update meshes and spaces if there are geometry changes
                if ~all(ControlPointsUpdate == obj.ControlPoints, 'all')
                    % update surface with offsets
                    for iPatch  = 1:obj.SpacesGeo.npatch
                        ind_loc = obj.SpacesGeo.gnum{iPatch};
                        % if args.FixNURBSWeights
                        %     srf(iPatch).coefs(1, :, :, :) = reshape(ControlPointsUpdate(ind_loc, 1).*ControlPointsUpdate(ind_loc, 4), srf(iPatch).number);
                        %     srf(iPatch).coefs(2, :, :, :) = reshape(ControlPointsUpdate(ind_loc, 2).*ControlPointsUpdate(ind_loc, 4), srf(iPatch).number);
                        %     srf(iPatch).coefs(3, :, :, :) = reshape(ControlPointsUpdate(ind_loc, 3).*ControlPointsUpdate(ind_loc, 4), srf(iPatch).number);
                        %     srf(iPatch).coefs(4, :, :, :) = reshape(obj.ControlPoints(ind_loc, 4), srf(iPatch).number);
                        % else
                            srf(iPatch).coefs(1, :, :, :) = reshape(ControlPointsUpdate(ind_loc, 1).*ControlPointsUpdate(ind_loc, 4), srf(iPatch).number);
                            srf(iPatch).coefs(2, :, :, :) = reshape(ControlPointsUpdate(ind_loc, 2).*ControlPointsUpdate(ind_loc, 4), srf(iPatch).number);
                            srf(iPatch).coefs(3, :, :, :) = reshape(ControlPointsUpdate(ind_loc, 3).*ControlPointsUpdate(ind_loc, 4), srf(iPatch).number);
                            srf(iPatch).coefs(4, :, :, :) = reshape(ControlPointsUpdate(ind_loc, 4), srf(iPatch).number);
                        % end
                    end
                    
                    obj.importSurface(srf, regions, boundaries);
                    obj.updatedCdP(x);
                end
            end

            for iRegion = 1:numel(obj.Regions)
                obj.Regions(iRegion).Material.optimizationUpdate(x);
            end
            obj.lastx = x;
        end
        
        function r = responses(obj, t, x, y)
            obj.optimizationUpdate(x)
            % get responses from elements (materials)
            r = responses@OPT_System(obj, t, x, y);

            indSmoothness = findStructName(obj.OptimizationResponses, "SurfaceSmoothness");
            if ~isempty(indSmoothness)
                r(indSmoothness) = obj.surfaceSmoothness(x);
            end

            if ~isempty(obj.GeometryConstraintName)
                xStruct = obj.xToStruct(x);
                unpackedStruct = namedargs2cell(xStruct);
                c = obj.GeometryConstraintFunction(unpackedStruct{:});
                indGeometryConstraints = contains(vertcat(obj.OptimizationResponses.Name), obj.GeometryConstraintName);
                r(indGeometryConstraints) = c;
            end
        end
        
        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.NumberOptimizationResponses, obj.NumberDOF);
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            obj.optimizationUpdate(x)

            % get responses from elements (materials)
            drdx = partial_r_partial_x@OPT_System(obj, t, x, y);

            indSmoothness = findStructName(obj.OptimizationResponses, "SurfaceSmoothness");
            if ~isempty(indSmoothness)
                [~, dSdx] = obj.surfaceSmoothness(x);
                drdx(indSmoothness, :) = dSdx;
            end
            % Geometry Constraints: numerical evaluation of gradient
            if ~isempty(obj.GeometryConstraintName)
                indGeometryConstraints = contains(vertcat(obj.OptimizationResponses.Name), obj.GeometryConstraintName);
                dcdx = obj.geometryConstraintGradient(x);
                drdx(indGeometryConstraints, :) = dcdx;
            end
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            obj.optimizationUpdate(x);
            % get responses from elements (materials)
            dedx = partial_e_partial_x@OPT_System(obj, t, x, y);
        end

        function Lx = function_Lx(obj, t, x, y, z)
            obj.optimizationUpdate(x);
            % get responses from elements (materials)
            Lx = function_Lx@OPT_System(obj, t, x, y, z);
        end
        
        function [p, dSdx, d2Sdx2] = surfaceSmoothness(obj, x)
            r = zeros(numel(obj.OptimizationControlPoints), 1);
            angles = zeros(numel(obj.OptimizationControlPoints), 1);
            r_ind = zeros(numel(obj.OptimizationControlPoints), 1);
            
            % find all angles and offsets first
            for iCtrlPnt = 1:numel(obj.OptimizationControlPoints)
                CtrlPntNr = obj.OptimizationControlPoints(iCtrlPnt).Numbers(1);
                angles(iCtrlPnt) = atan2(obj.ControlPoints(CtrlPntNr, 2), obj.ControlPoints(CtrlPntNr, 1));
                paramNr = find(obj.OptimizationControlPoints(iCtrlPnt).Name == vertcat(obj.OptimizationParameters.Name));
                r_ind(iCtrlPnt) = paramNr;
                r(iCtrlPnt) = x(paramNr);
            end
            [~, sort_ind] = sort(angles);
            deltar = diff(angles(sort_ind));
            % Penalty matrix which containts angle differences
            K = zeros(numel(r), numel(r));
            for iCtrlPnt = 1:numel(deltar)
                K(iCtrlPnt, iCtrlPnt) = K(iCtrlPnt, iCtrlPnt) + 1./deltar(iCtrlPnt);
                K(iCtrlPnt+1, iCtrlPnt) = K(iCtrlPnt+1, iCtrlPnt) - 1./deltar(iCtrlPnt);
                K(iCtrlPnt, iCtrlPnt+1) = K(iCtrlPnt, iCtrlPnt+1) - 1./deltar(iCtrlPnt);
                K(iCtrlPnt+1, iCtrlPnt+1) = K(iCtrlPnt+1, iCtrlPnt+1) + 1./deltar(iCtrlPnt);
            end
            p = r(sort_ind)'*K*r(sort_ind);

            dSdx = zeros(obj.NumberOptimizationParameters, 1);
            dSdx(r_ind(sort_ind)) = 2*K*r(sort_ind);
            d2Sdx2(r_ind(sort_ind), r_ind(sort_ind)) = 2*K;
        end

        function dcdx = geometryConstraintGradient(obj, x)
            xStruct = obj.xToStruct(x);
            unpackedStruct = namedargs2cell(xStruct);
            c0 = obj.GeometryConstraintFunction(unpackedStruct{:});
            
            dcdx = zeros(numel(c0), obj.NumberOptimizationParameters);
            for iParam = 1:obj.NumberOptimizationParameters
                x1 = x;
                Step = (obj.OptimizationParameters(iParam).Max - obj.OptimizationParameters(iParam).Min)*1e-6;
                x1(iParam) = x1(iParam) + Step;
                xStruct1 = obj.xToStruct(x1);
                unpackedStruct1 = namedargs2cell(xStruct1);
                c1 = obj.GeometryConstraintFunction(unpackedStruct1{:});
                dcdx(:, iParam) = (c1-c0)/Step;
            end
        end

        function updatedCdP(obj, x)
            % update only if there is a geometry function set (aka it shall be optimized)
            if isempty(obj.GeometryFunction)
                obj.dCdP = [];
                return
            end

            % find which parameters are actually used by the geometry function
            geoNames = fieldnames(obj.StandardParameters);
            usedParams = 0;
            indUsedParams = [];
            for iParam = 1:numel(obj.OptimizationParameters)
                if any(obj.OptimizationParameters(iParam).NameMap == geoNames)
                    usedParams = usedParams+1;
                    % checkParams.(obj.OptimizationParameters(iParam).Name) = x(iParam);
                    checkParams(usedParams).Name = obj.OptimizationParameters(iParam).Name;
                    checkParams(usedParams).NameMap = obj.OptimizationParameters(iParam).NameMap;
                    checkParams(usedParams).Index = obj.OptimizationParameters(iParam).Index;
                    checkParams(usedParams).Value = x(iParam);
                    % make numerical step size relative to parameter ranges
                    steps(usedParams) = (obj.OptimizationParameters(iParam).Max - obj.OptimizationParameters(iParam).Min)*1e-6;
                    indUsedParams = [indUsedParams, iParam];
                end
            end

            obj.dCdP = zeros([size(obj.ControlPoints), obj.NumberOptimizationParameters]);
            if usedParams > 0
                obj.dCdP(:,:,indUsedParams) = getdCdP(obj.GeometryFunction, obj.StandardParameters, checkParams, obj.SpacesGeo, steps);
            end
            % check optimization control points
            for iCtrlPntOffsets = 1:numel(obj.OptimizationControlPoints)
                paramNr = findStructName(obj.OptimizationParameters, obj.OptimizationControlPoints(iCtrlPntOffsets).Name);
                dim = obj.OptimizationControlPoints(iCtrlPntOffsets).Dimension;
                for iCtrlPnt = 1:numel(obj.OptimizationControlPoints(iCtrlPntOffsets).Numbers)
                    CtrlPntNr = obj.OptimizationControlPoints(iCtrlPntOffsets).Numbers(iCtrlPnt);
                    if dim == "x"
                        obj.dCdP(CtrlPntNr, 1, paramNr) = 1;
                    elseif dim == "y"
                        obj.dCdP(CtrlPntNr, 2, paramNr) = 1;
                    elseif dim == "r"
                        angle = obj.OptimizationControlPoints(iCtrlPntOffsets).Angles(iCtrlPnt);
                        obj.dCdP(CtrlPntNr, 1, paramNr) = cos(angle);
                        obj.dCdP(CtrlPntNr, 2, paramNr) = sin(angle);
                    end
                end
            end
        end

        function addOptimizationResponse(obj, name)
            addOptimizationResponse@OPT_Element(obj, name);
            % pass response name to the materials
            for iEl = 1:numel(obj.Elements)
                if isa(obj.Elements(iEl).Element, "OPT_Element")
                    obj.Elements(iEl).Element.addOptimizationResponse(name);
                end
            end
            obj.lastx = [];
            obj.dCdP = [];
        end

        function resetOptimizationParameters(obj)
            resetOptimizationParameters@OPT_System(obj);
            obj.OptimizationControlPoints = struct('Name', {}, 'Numbers', {}, 'Dimension', {});
        end

        function addGeometryConstraintFunction(obj, name, func)
            obj.GeometryConstraintFunction = func;
            xStruct = obj.StandardParameters;
            unpackedStruct = namedargs2cell(xStruct);
            ndim = numel(func(unpackedStruct{:}));
            obj.GeometryConstraintName = name;
            for iDim = 1:ndim
                obj.addOptimizationResponse(name+num2str(iDim));
            end
        end

        % Functions for adding responses to the element
        function addOptimizationParameter(obj, name, initVal, minVal, maxVal, args)
            arguments
                obj 
                name 
                initVal 
                minVal 
                maxVal 
            end
            arguments (Repeating)
                args
            end
            addOptimizationParameter@OPT_Element(obj, name, initVal, minVal, maxVal, args{:});
            % pass parameter name to the materials
            for iEl = 1:numel(obj.Elements)
                if isa(obj.Elements(iEl).Element, "OPT_Element")
                    obj.Elements(iEl).Element.addOptimizationParameter(name, initVal, minVal, maxVal, args{:});
                end
            end
            obj.lastx = [];
            obj.dCdP = [];
        end

        % dim: "x", "y", "r"
        function addOptimizationControlPointOffset(obj, name, numbers, dim, initVal, minVal, maxVal)
            assert(any(dim==["x", "y", "r"]), "The dimension mus be either x, y or r!");
            obj.addOptimizationParameter(name, initVal, minVal, maxVal);
            pos = numel(obj.OptimizationControlPoints) + 1;
            obj.OptimizationControlPoints(pos).Name = name;
            obj.OptimizationControlPoints(pos).Numbers = numbers;
            obj.OptimizationControlPoints(pos).Dimension = dim;
            % Angle for radial offset fixed from beginning
            obj.OptimizationControlPoints(pos).Angles = atan2(obj.ControlPoints(numbers, 2), obj.ControlPoints(numbers, 1));
        end
        
        % individually add all control points (symmetrically) on a given radius
        function addOptimizationControlPointOffsetRadius(obj, name, radius, initVal, minVal, maxVal, args)
            arguments
                obj 
                name 
                radius 
                initVal 
                minVal 
                maxVal 
                args.tol = 1e-5; % high tolerance since points do not necessarily lie on radius
                args.symmetric = false;
            end
            radiuCP = vecnorm(obj.ControlPoints(:,1:2), 2, 2);
            indCP = abs(radiuCP-radius) < args.tol;

            if args.symmetric
                angle = atan2(obj.ControlPoints(indCP,2), obj.ControlPoints(indCP,1));
                pointNr = find(indCP);
                [~ , indAngle] = sort(angle);
                for iPoint = 1:numel(indAngle)/2
                    obj.addOptimizationControlPointOffset(name+iPoint, [pointNr(indAngle(iPoint)), pointNr(indAngle(end+1-iPoint))], "r", initVal, minVal, maxVal);
                end
                if mod(numel(indAngle), 2) == 1
                    obj.addOptimizationControlPointOffset(name+(iPoint+1), pointNr(indAngle((end+1)/2)), "r", initVal, minVal, maxVal);
                end
            else
                pointNr = find(indCP);
                for iPoint = 1:numel(pointNr)
                    obj.addOptimizationControlPointOffset(name+iPoint, pointNr(iPoint), "r", initVal, minVal, maxVal);
                end
            end
        end

        function plotOptimizationControlPoints(obj, args)
            arguments
                obj 
                args.DrawText (1,1) logical = false;
                args.FontSize = 14;
                args.MarkerSize = 15;
                args.Color = TUDa_getColor("9b");
            end
            indices = [];
            for iCtrlPts = 1:numel(obj.OptimizationControlPoints)
                indices = [indices, reshape(obj.OptimizationControlPoints(iCtrlPts).Numbers, 1, [])];
            end

            scatter(obj.ControlPoints(indices, 1), obj.ControlPoints(indices, 2), "filled", 'MarkerFaceColor', args.Color, 'SizeData', args.MarkerSize, Marker='o')
            if args.DrawText
                text(obj.ControlPoints(indices, 1), obj.ControlPoints(indices, 2), string(indices), "HorizontalAlignment", "center", "VerticalAlignment", "middle", "FontSize", args.FontSize);
            end
        end

        function stop = plotFunction(obj, x, optimValues, state)
            obj.optimizationUpdate(x);
            % set(gcf, "Name", "Geometry")
            obj.plotGeometry("FigureName", "Optimization Plot Function", "FocusFigure", false);
            if ~isempty(obj.GeometryFunction)
                nrbexport(obj.Surface, obj.SaveDirectory + "/" + obj.Name+"Opt"+string(optimValues.iteration)+".txt")
            end
            stop = false;
        end

        function xStruct = xToStruct(obj, x)
            xStruct = obj.StandardParameters;
            geoNames = fieldnames(obj.StandardParameters);
            for iParam = 1:obj.NumberOptimizationParameters
                % if any(obj.OptimizationParameters(iParam).Name == geoNames)
                %     xStruct.(obj.OptimizationParameters(iParam).Name) = x(iParam);
                % end
                if any(obj.OptimizationParameters(iParam).NameMap == geoNames)
                    ind = obj.OptimizationParameters(iParam).Index;
                    xStruct.(obj.OptimizationParameters(iParam).NameMap)(ind) = x(iParam);
                end
            end
        end
    end
end

 