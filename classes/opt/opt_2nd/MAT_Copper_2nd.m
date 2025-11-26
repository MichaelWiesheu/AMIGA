classdef MAT_Copper_2nd < MAT_Magnetic_OPT_2nd

    methods (Access = public)
        function obj = MAT_Copper_2nd(region, number)
            obj@MAT_Magnetic_OPT_2nd(region, number);
            obj.RelativePermeability = 1;
            obj.Conductivity = 5.96e7;
            obj.Density = 8960;
            obj.PlotColor = "#E9503E";
            obj.CostPerKG = 10;
        end
    end
end