classdef MAT_Air < MAT_Magnetic

    methods (Access = public)
        function obj = MAT_Air(region, number)
            %https://theengineeringmindset.com/properties-of-air-at-atmospheric-pressure/
            obj@MAT_Magnetic(region, number, "RelativePermeability", 1, "Density", 1.2047, "PlotColor", "#009CDA");
        end
    end
end