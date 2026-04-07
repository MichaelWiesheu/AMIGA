% MAT_OPT: optimization class extending MAT for derivatives of basic properties
%
%   material = MAT_OPT(region, regionNumbers, args);
%
% INPUT:
%
%   region:          object holding FE spaces and meshes (IGA_Region_OPT)
%   regionNumbers:   array holding the region numbers that the material is set to
%   args:            additional arguments that define the material
%
% OUTPUT:
%
%   obj:    MAT_OPT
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

classdef MAT_OPT < MAT & OPT_Element
    properties (Access = public)
        SpaceGeo;   % spaces for the geometric (NURBS) mapping
    end

    methods (Access = public)
        function obj = MAT_OPT(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
                args.Density = 0;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7, 0.7, 0.7];
            end
            obj@MAT(region, regionNumbers, "Density", args.Density, "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor);
            elementNumbers = obj.Region.getRegionNumbers(obj.RegionNumbers);
            if isa(region, "IGA_Region")
                obj.SpaceGeo = SPACE_2D(obj.Region.SpacesGeoEval(elementNumbers), obj.Region.SpacesGeo.gnum(elementNumbers), obj.Region.SpacesGeo.ncomp);
            end
        end

        function optimizationUpdate(obj, x)
            % update spaces and meshes for new geometry
            elementNumbers = obj.Region.getRegionNumbers(obj.RegionNumbers);
            obj.Mesh = MESH_2D(obj.Region.MeshesEval(elementNumbers), "length", obj.Region.Length);
            obj.Space = SPACE_2D(obj.Region.SpacesEval(elementNumbers), obj.Region.Spaces.gnum(elementNumbers), obj.Region.Spaces.ncomp);
            obj.SpaceGeo = SPACE_2D(obj.Region.SpacesGeoEval(elementNumbers), obj.Region.SpacesGeo.gnum(elementNumbers), obj.Region.SpacesGeo.ncomp);
        
            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element")
                    obj.Excitations(iExc).Excitation.optimizationUpdate(x);
                end
            end
        end

        function r = responses(obj, t, x, y)
            r = zeros(obj.NumberOptimizationResponses, 1);
            if obj.NumberOptimizationResponses == 0 
                return 
            end
            indArea = findStructName(obj.OptimizationResponses, "Area");
            if ~isempty(indArea) 
                r(indArea) = obj.getArea();
            end
            indVolume = findStructName(obj.OptimizationResponses, "Volume");
            if ~isempty(indVolume)
                r(indVolume) = obj.getVolume();
            end
            indMass = findStructName(obj.OptimizationResponses, "Mass");
            if ~isempty(indMass)
                r(indMass) = obj.getMass();
            end
            indCost = findStructName(obj.OptimizationResponses, "Cost");
            if ~isempty(indCost)
                r(indCost) = obj.getCost();
            end

            for iEXC = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iEXC).Excitation, "OPT_Element")
                    r = r + obj.Excitations(iEXC).Excitation.responses(t, x, y);
                end
            end
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.NumberOptimizationResponses, obj.Space.ndof);

            for iEXC = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iEXC).Excitation, "OPT_Element")
                    drdy = drdy + obj.Excitations(iEXC).Excitation.partial_r_partial_y(t, x, y);
                end
            end
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            drdx = zeros(obj.NumberOptimizationResponses, obj.NumberOptimizationParameters);
            
            indArea = findStructName(obj.OptimizationResponses, "Area");
            if ~isempty(indArea) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                drdx(indArea, :) = obj.Region.Symmetry*int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end
            indVolume = findStructName(obj.OptimizationResponses, "Volume");
            if ~isempty(indVolume) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                drdx(indVolume, :) = obj.Region.Symmetry*obj.Mesh.length*int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end
            indMass = findStructName(obj.OptimizationResponses, "Mass");
            if ~isempty(indMass) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                drdx(indMass, :) = obj.Region.Symmetry*obj.getDensity()*obj.getFillFactor()*obj.Mesh.length*int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end
            indCost = findStructName(obj.OptimizationResponses, "Cost");
            if ~isempty(indCost) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                drdx(indCost, :) = obj.Region.Symmetry*obj.getCostperKG()*obj.getDensity()*obj.getFillFactor()*obj.Mesh.length*int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end

            for iEXC = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iEXC).Excitation, "OPT_Element")
                    drdx = drdx + obj.Excitations(iEXC).Excitation.partial_r_partial_x(t, x, y);
                end
            end
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = zeros(obj.Space.ndof, obj.NumberOptimizationParameters);

            for iEXC = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iEXC).Excitation, "OPT_Element")
                    dedx = dedx + obj.Excitations(iEXC).Excitation.partial_e_partial_x(t, x, y);
                end
            end
        end

        function [subspace, indices] = extractSpaceGeo(obj, regionNumbers)
            % function for extracting a subspace of space_geo
            assert(all(ismember(regionNumbers, obj.RegionNumbers)), "Can only extract subspaces of regions that belong to the material!");
            subRegions = obj.Region.getRegionNumbers(regionNumbers);
            subspace = SPACE_2D(obj.Region.SpacesGeoEval(subRegions), obj.Region.SpacesGeo.gnum(subRegions), obj.Region.SpacesGeo.ncomp);
            if nargout > 1
                [~, ~, indices] = intersect(subspace.gnum, obj.SpaceGeo.gnum);
            end
        end
    end
end