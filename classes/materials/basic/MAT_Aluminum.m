classdef MAT_Aluminum < MAT_Magnetic_OPT_2nd

    methods (Access = public)
        function obj = MAT_Aluminum(region, number)
            obj@MAT_Magnetic_OPT_2nd(region, number);
            obj.setRelativePermeability(1);
            obj.setConductivity(35e6);
            obj.setDensity(2700);
            obj.setPlotColor("#BCC6CC");
            obj.setCostperKG(3);
        end
    end
end