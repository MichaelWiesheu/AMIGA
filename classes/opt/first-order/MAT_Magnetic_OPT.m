% MAT_Magnetic_OPT: equation element for magnetoquasistatic magnetic optimization
%
%   material = MAT_Magnetic_OPT(region, regionNumbers, args);
%
% INPUT:
%
%   region:          object holding FE spaces and meshes (IGA_Region_OPT)
%   regionNumbers:   array holding the region numbers that the material is set to
%   args:            additional arguments that define the material
%
% OUTPUT:
%
%   obj:    MAT_Magnetic_OPT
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


classdef MAT_Magnetic_OPT < MAT_Magnetic & MAT_OPT
    properties 
        MagnetizationFunction;      % function in case of parameter dependent magnetization direction
        MagnetizationParameter;     % name of that parameter
    end

    methods (Access = public)
        function obj = MAT_Magnetic_OPT(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
                args.MagnetizationFunction = []; 
                args.MagnetizationParameter = []; 
                % standard attributs
                args.CostPerKG = 0;
                args.Density = 0;
                args.FillFactor = 1;
                args.IsLinear (1,1) logical = true;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7,0.7,0.7];
                % 
                args.FEMMname = [];
                args.RelativePermeability = 1;
                args.Conductivity = 0;
                args.LaminationThickness = 0;
                args.Remanence = 0;
                args.Coercivity = 0;
                args.MagnetizationDirection = 0;
            end
            obj@MAT_Magnetic(region, regionNumbers, "CostPerKG", args.CostPerKG , "Density", args.Density, "FillFactor", args.FillFactor, ...
                "IsLinear", args.IsLinear, "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor, ...
                "FEMMname", args.FEMMname, "RelativePermeability", args.RelativePermeability, "Conductivity", args.Conductivity, "LaminationThickness", args.LaminationThickness, ...
                "Remanence", args.Remanence, "Coercivity", args.Coercivity, "MagnetizationDirection", args.MagnetizationDirection);
            obj@MAT_OPT(region, regionNumbers); % unneeded call to not throw errors, will be ignored.

            obj.MagnetizationFunction = args.MagnetizationFunction;
            obj.MagnetizationParameter = args.MagnetizationParameter;
        end

        function optimizationUpdate(obj, x)
            optimizationUpdate@MAT_OPT(obj, x);
            % update remanence direction
            if ~isempty(obj.MagnetizationFunction) && ~isempty(obj.MagnetizationParameter)
                indAngle = findStructName(obj.OptimizationParameters, obj.MagnetizationParameter);
                % only uniform magnetization allowed as parameter
                newAngle = obj.MagnetizationFunction(x(indAngle));
                obj.MagnetizationDirection = @(x,y) ones(size(x))* newAngle;
            end
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = partial_e_partial_x@MAT_OPT(obj, t, x, y);

            if ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                if obj.IsLinear
                    nu = obj.getReluctivity();
                    dedx = dedx + obj.Mesh.length*nu*int_D_DP_gradu_u_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, dCdP);
                else
                    dedx = dedx + obj.Mesh.length*int_D_DP_gradu_u_nu_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, dCdP, obj);
                end

                if obj.Coercivity ~= 0
                    dedx = dedx - obj.Mesh.length*int_D_DP_gradv_Hc_bot(obj.Space, obj.SpaceGeo, obj.Mesh, dCdP, obj);
                end
            end

            % change of RHS due to change of magnetization direction
            if ~isempty(obj.MagnetizationFunction) && ~ isempty(obj.MagnetizationParameter)
                % Find angle index
                indAngle = findStructName(obj.OptimizationParameters, obj.MagnetizationParameter);
                angle = obj.MagnetizationFunction(x(indAngle));
                % Numerical evaluation how parameter changes angle
                Step = (obj.OptimizationParameters(indAngle).Max - obj.OptimizationParameters(indAngle).Min)*1e-4;
                dAngledP = (obj.MagnetizationFunction(x(indAngle)+Step) - angle)/Step;
                dedx(:, indAngle) = dedx(:, indAngle) - obj.Mesh.length*dAngledP*int_d_dalpha_gradv_Hc_bot(obj.Space, obj.Mesh, obj);
            end

        end
    end
end