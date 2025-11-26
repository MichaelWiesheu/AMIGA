classdef MAT_Air_2nd < MAT_Magnetic_OPT_2nd

    methods (Access = public)
        function obj = MAT_Air_2nd(region, number)
            obj@MAT_Magnetic_OPT_2nd(region, number);
            %https://theengineeringmindset.com/properties-of-air-at-atmospheric-pressure/
            obj.RelativePermeability = 1;
            obj.Conductivity = 0;
            obj.Density = 1.2047;
            obj.PlotColor = "#009CDA";
            obj.CostPerKG = 0;
        end
    end
end