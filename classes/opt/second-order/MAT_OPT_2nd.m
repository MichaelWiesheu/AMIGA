% MAT_OPT_2nd: optimization class extending MAT_OPT for second order derivatives of basic properties
%
%   material = MAT_OPT_2nd(region, regionNumbers, args);
%
% INPUT:
%
%   region:          object holding FE spaces and meshes (IGA_Region_OPT_2nd)
%   regionNumbers:   array holding the region numbers that the material is set to
%   args:            additional arguments that define the material
%
% OUTPUT:
%
%   obj:    MAT_OPT_2nd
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


classdef MAT_OPT_2nd < MAT_OPT & OPT_Element_2nd
    properties (Access = public)
        
    end

    methods (Access = public)
        function obj = MAT_OPT_2nd(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
            end
            arguments (Repeating)
                args;
            end
            obj@MAT_OPT(region, regionNumbers, args{:});
        end

        function Lxx = function_Lxx(obj, t, x, y, z)
            Lxx = zeros(obj.NumberOptimizationParameters, obj.NumberOptimizationParameters, obj.NumberOptimizationResponses);
            
            indArea = findStructName(obj.OptimizationResponses, "Area");
            if ~isempty(indArea) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indArea) = obj.Region.Symmetry*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end
            indVolume = findStructName(obj.OptimizationResponses, "Volume");
            if ~isempty(indVolume) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indVolume) = obj.Region.Symmetry*obj.Mesh.length*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end
            indMass = findStructName(obj.OptimizationResponses, "Mass");
            if ~isempty(indMass) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indMass) = obj.Region.Symmetry*obj.Mesh.length*obj.getDensity()*obj.FillFactor*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end
            indCost = findStructName(obj.OptimizationResponses, "Cost");
            if ~isempty(indCost) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indCost) = obj.Region.Symmetry*obj.Mesh.length*obj.getDensity()*obj.FillFactor*obj.getCostperKG()*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end

            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element_2nd")
                    Lxx_el = obj.Excitations(iExc).Excitation.function_Lxx(t, x, y, z);
                    if ~isempty(Lxx_el)
                        Lxx = Lxx + Lxx_el;
                    end
                end
            end
        end

        function Lxy = function_Lxy(obj, t, x, y, z)
            if obj.NumberOptimizationResponses == 0 || obj.NumberOptimizationParameters == 0
                Lxy = zeros(obj.NumberOptimizationParameters, obj.Space.ndof, obj.NumberOptimizationResponses);
            else
                Lxy = sptensor([], [], [obj.NumberOptimizationParameters, obj.Space.ndof, obj.NumberOptimizationResponses]);
            end

            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element_2nd")
                    Lxy_el = obj.Excitations(iExc).Excitation.function_Lxy(t, x, y, z);
                    if ~isempty(Lxy_el)
                        Lxy = Lxy + Lxy_el;
                    end
                end
            end
        end

        function Lyy = function_Lyy(obj, t, x, y, z)
            if obj.NumberOptimizationResponses == 0
                Lyy = zeros(obj.Space.ndof, obj.Space.ndof, obj.NumberOptimizationResponses);
            else
                Lyy = sptensor([], [], [obj.Space.ndof, obj.Space.ndof, obj.NumberOptimizationResponses]);
            end

            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element_2nd")
                    Lyy_el = obj.Excitations(iExc).Excitation.function_Lyy(t, x, y, z);
                    if ~isempty(Lyy_el)
                        Lyy = Lyy + Lyy_el;
                    end
                end
            end
        end
    end
end