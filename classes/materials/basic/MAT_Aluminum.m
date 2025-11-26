classdef MAT_Aluminum < MAT_Magnetic_OPT

    methods (Access = public)
        function obj = MAT_Aluminum(region, number)
            obj@MAT_Magnetic_OPT(region, number);
            obj.RelativePermeability = 1;
            obj.Conductivity = 35e6;
            obj.Density = 2700;
            obj.PlotColor = "#BCC6CC";
            obj.CostPerKG = 2;
        end
    end
end