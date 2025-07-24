classdef MAT_Copper < MAT_Magnetic_OPT & MAT_Thermal & MAT_Mechanical

    methods (Access = public)
        function obj = MAT_Copper(region, number)
            obj@MAT_Magnetic_OPT(region, number);
            obj.MuRel = 1;
            obj.Sigma = 5.96e7;
            obj.Rho = 8960;
            obj.Cp = 382;
            obj.Kappa = 401;
            obj.PlotColor = "#E9503E";
            obj.CostPerKG = 10;
            % https://www.mit.edu/~6.777/matprops/copper.htm
            obj.Nu = 0.34; 
            obj.E = 13e7;
            % http://hyperphysics.phy-astr.gsu.edu/hbase/Tables/rstiv.html
            obj.alpha = 0.00386;
            obj.sigma0 = 5.95e7;
        end
    end
end