classdef MAT_Magnetic_OPT < MAT_Magnetic & MAT_OPT
    properties 
        MagnetizationFunction;      %  function in case of parameter dependent magnetization direction
        MagnetizationParameter;     % name of that parameter
    end

    methods (Access = public)
        function obj = MAT_Magnetic_OPT(region, regionNumbers, args)
            arguments
                region {mustBeA(region, {'IGA_RegionMagnetic_OPT'})};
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
                    dedx = dedx - obj.Mesh.length*nu*int_D_DP_gradu_u_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, dCdP);
                else
                    dedx = dedx - obj.Mesh.length*int_D_DP_gradu_u_nu_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, dCdP, obj);
                end

                if obj.Coercivity ~= 0
                    dedx = dedx + obj.Mesh.length*int_D_DP_gradv_Hc_bot(obj.Space, obj.SpaceGeo, obj.Mesh, dCdP, obj);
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
                dedx(:, indAngle) = dedx(:, indAngle) + obj.Mesh.length*dAngledP*int_d_dalpha_gradv_Hc_bot(obj.Space, obj.Mesh, obj);
            end

        end
        % TBD add second order derivatives also directly here...
    end
end