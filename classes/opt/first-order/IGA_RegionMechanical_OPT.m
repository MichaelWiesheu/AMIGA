% IGA_RegionMechanical_OPT: extension of IGA_Region_OPT for optimization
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


classdef IGA_RegionMechanical_OPT <  IGA_RegionMechanical & IGA_Region_OPT

    properties
        MaxStress;
        Penalization;
    end

    methods
        function obj = IGA_RegionMechanical_OPT(subdivisions, degrees, length, args)
            arguments
                subdivisions (1, 2) double  = [5, 5];
                degrees (1, 2) double = [2, 2];
                length (1, 1) double = 1;
                args.degreeQuadrature = degrees + [1, 1];
            end
            obj@IGA_RegionMechanical(subdivisions, degrees, length, "degreeQuadrature", args.degreeQuadrature);
        end

        function r = responses(obj, t, x, y)
            r = responses@IGA_Region_OPT(obj, t, x, y);

            indStressNorm = findStructName(obj.OptimizationResponses, "StressNorm");
            if ~isempty(indStressNorm)
                int_sigma_p = 0;
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    yiel = y(ind_iel);
                    int_sigma_p = int_sigma_p + obj.Elements(iEl).Element.getStressPenalized(yiel, obj.MaxStress, obj.Penalization);
                end
                r(indStressNorm) = int_sigma_p^(1/obj.Penalization);
            end
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = partial_r_partial_y@IGA_Region_OPT(obj, t, x, y);

            indStressNorm = findStructName(obj.OptimizationResponses, "StressNorm");
            if ~isempty(indStressNorm)
                int_sigma_p = 0;
                int_d_du_sigma_p = zeros(size(y));
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    yiel = y(ind_iel);
                    int_sigma_p = int_sigma_p + obj.Elements(iEl).Element.getStressPenalized(yiel, obj.MaxStress, obj.Penalization);
                    int_d_du_sigma_p(ind_iel) = int_d_du_sigma_p(ind_iel) + obj.Elements(iEl).Element.getStressPenalizedDer(yiel, obj.MaxStress, obj.Penalization);
                end
                drdy(indStressNorm, :) = 1./obj.Penalization.*int_sigma_p.^(1/obj.Penalization-1).*int_d_du_sigma_p;
            end
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            drdx = partial_r_partial_x@IGA_Region_OPT(obj, t, x, y);

            indStressNorm = findStructName(obj.OptimizationResponses, "StressNorm");
            if ~isempty(indStressNorm)
                int_sigma_p = 0;
                int_d_dx_sigma_p = zeros(1, size(x, 1));
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    yiel = y(ind_iel);
                    int_sigma_p = int_sigma_p + obj.Elements(iEl).Element.getStressPenalized(yiel, obj.MaxStress, obj.Penalization);
                    int_d_dx_sigma_p = int_d_dx_sigma_p + obj.Elements(iEl).Element.getStressPenalizedDerP(yiel, obj.MaxStress, obj.Penalization);
                end
                drdx(indStressNorm, :) = drdx(indStressNorm, :) + 1./obj.Penalization.*int_sigma_p.^(1/obj.Penalization-1).*int_d_dx_sigma_p;
            end
        end

        function addOptimizationResponseStressNorm(obj, maxStress, penalization)
            obj.addOptimizationResponse("StressNorm");
            obj.MaxStress = maxStress;
            obj.Penalization = penalization;
        end
    end
end

