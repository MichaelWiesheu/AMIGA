classdef MAT_Copper < MAT_Magnetic_OPT_2nd

    methods (Access = public)
        function obj = MAT_Copper(region, number)
            obj@MAT_Magnetic_OPT_2nd(region, number);
            obj.setRelativePermeability(1);
            obj.setConductivity(5.8e7);
            obj.setDensity(8960);
            obj.setPlotColor("#E9503E");
            obj.setCostperKG(15);
        end
    end
end