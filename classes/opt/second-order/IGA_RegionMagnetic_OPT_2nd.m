% IGA_RegionMagnetic_OPT_2nd: extension of IGA_RegionMagnetic_OPT for second order optimization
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


classdef IGA_RegionMagnetic_OPT_2nd <  IGA_RegionMagnetic_OPT & IGA_Region_OPT_2nd

    properties
        
    end

    methods
        function obj = IGA_RegionMagnetic_OPT_2nd(subdivisions, degrees, length, args)
            arguments
                subdivisions (1, 2) double  = [5, 5];
                degrees (1, 2) double = [2, 2];
                length (1, 1) double = 1;
                args.degreeQuadrature = degrees + [1, 1];
                args.Symmetry = 1;
            end
            obj@IGA_RegionMagnetic_OPT(subdivisions, degrees, length, "degreeQuadrature",args.degreeQuadrature, "Symmetry", args.Symmetry);
        end
    end
end

