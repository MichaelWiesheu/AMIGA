% EXC_OPT: extension of the EXC class for optimization
%
% INPUT:
%
%   material:            MAT_OPT element
%   regionNumbers:       optional argument if only certain region numbers of the material are affected
%
%
% OUTPUT:
%
%   obj:    EXC_OPT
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


classdef EXC_OPT < EXC & OPT_Element
    properties (Access = public)
        SpaceGeo;
        LocalIndicesGeo;
    end


    methods (Access = public)
        function obj = EXC_OPT(material, regionNumbers)
            arguments
                material MAT_OPT
                regionNumbers = material.RegionNumbers;
            end
            obj@EXC(material, regionNumbers)
            [obj.SpaceGeo, obj.LocalIndicesGeo] = material.extractSpaceGeo(regionNumbers);
        end

        function optimizationUpdate(obj, x)
            [obj.Mesh, obj.Space, obj.LocalIndices] = obj.ParentMaterial.extractMeshSpace(obj.RegionNumbers);
            obj.SpaceGeo = obj.ParentMaterial.extractSpaceGeo(obj.RegionNumbers);
        end
    end
end