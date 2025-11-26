classdef MAT_IronAnalytic1 < MAT_Magnetic
    properties
        J0 = 1.5;
    end

    methods (Access = public)
        function obj = MAT_IronAnalytic1(region, regionNumbers)
            obj@MAT_Magnetic(region, regionNumbers);
            obj.setLinear(false);
            obj.setConductivity(1e7);
            obj.setDensity(7800);
            obj.Hvalues = linspace(0, 1e5, 1e4);
            obj.Bvalues = obj.Mu0*obj.Hvalues + (2*obj.J0)./pi* atan(pi*(obj.RelativePermeability-1)*obj.Mu0.*obj.Hvalues/(2*obj.J0));
            obj.fitHBspline(false);
        end
    end
end