classdef MAT_Copper < MAT_Magnetic_OPT

    methods (Access = public)
        function obj = MAT_Copper(region, number)
            obj@MAT_Magnetic_OPT(region, number);
            obj.RelativePermeability = 1;
            obj.Conductivity = 5.96e7;
            obj.Density = 8960;
            obj.PlotColor = "#E9503E";
            obj.CostPerKG = 10;
        end
    end
end