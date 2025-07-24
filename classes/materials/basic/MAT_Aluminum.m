classdef MAT_Aluminum < MAT_Magnetic & MAT_Thermal

    methods (Access = public)
        function obj = MAT_Aluminum(region, number)
            obj@MAT_Magnetic(region, number);
            obj.MuRel = 1;
            obj.Sigma = 35e6;
            obj.Rho = 2700;
            obj.Cp = 896;
            obj.Kappa = 220;
            obj.PlotColor = "#BCC6CC";
            obj.CostPerKG = 2;
            % Temperature dependent properties
            obj.alpha = 0.00429;
            obj.sigma0 = 3.77e7;
        end
    end
end