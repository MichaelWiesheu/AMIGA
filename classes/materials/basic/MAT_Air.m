classdef MAT_Air < MAT_Magnetic_OPT_2nd

    methods (Access = public)
        function obj = MAT_Air(region, number)
            obj@MAT_Magnetic_OPT_2nd(region, number, "RelativePermeability", 1, "Density", 1.2047, "PlotColor", "#009CDA");
        end
    end
end