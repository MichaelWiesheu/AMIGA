% EXC_MagneticForce: EXPERIMENTAL!! mechancial forces driven by a magnetic field
%
% INPUT:
%
%   material,               MAT_Mechanical
%   regionNumbers           
%   magneticMaterial        MAT_Magnetic, which has been solved previously, same discretization
%
%
% OUTPUT:
%
%   obj:    EXC_MagneticForce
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


classdef EXC_MagneticForce < EXC
    properties
        MagneticMat;
    end

    methods
        function obj = EXC_MagneticForce(material, regionNumbers, magneticMaterial)
            arguments
                material MAT_Mechanical
                regionNumbers 
                magneticMaterial MAT_Magnetic
            end
            obj@EXC(material, regionNumbers);
            obj.MagneticMat = magneticMaterial;
        end

        function [Fnonlin, Flin] = getEXCvalues(obj, t)
            Flin = zeros(obj.Space.ndof, 1);
            a = obj.MagneticMat.Solution.Values;
            % TBD assert a exists
            % TBD extract (sub?)space from magnetic material
            Fnonlin = int_maxwell_stress(obj.Space, obj.MagneticMat.Space, obj.Mesh, a, obj.MagneticMat);
        end
    end
end