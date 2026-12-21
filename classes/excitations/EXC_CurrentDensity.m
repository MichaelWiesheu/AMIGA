% EXC_CurrentDensity: current excitation by a prescribed current density
%
% INPUT:
%
%   material                    MAT_Magnetic
%   regionNumbers               affected region numbers of the material
%   currentDensityFunction      function in time that describes the current density
%
%
% OUTPUT:
%
%   obj:    EXC_CurrentDensity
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


classdef EXC_CurrentDensity < EXC
    properties
        
    end

    methods
        function obj = EXC_CurrentDensity(material, regionNumbers, currentDensityFunction)
            obj@EXC(material, regionNumbers);
            material.addCurrentPostprocessing(obj, obj.RegionNumbers);
            obj.setValue(currentDensityFunction);
        end

        function J = getCurrentDensity(obj, t, x, y, ~, ~)
            if obj.IsSpaceDependent && obj.IsTimeDependent
                spaceFunc = obj.ExcitationFunction(t);
                J = spaceFunc(x,y);
            elseif obj.IsSpaceDependent
                J = obj.ExcitationFunction(x,y);
            elseif obj.IsTimeDependent
                J = ones(size(x))*obj.ExcitationFunction(t);
            else
                J = ones(size(x))*obj.ExcitationFunction;
            end
        end

        function Pv = getLossDensity(obj, t, x, ~, ~, reg)
            Pv = zeros(size(x));
        end
    end
end