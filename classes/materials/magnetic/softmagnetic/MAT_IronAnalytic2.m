classdef MAT_IronAnalytic2 < MAT_Magnetic
    properties
        Js = 1.5;
        a = 0.2;
    end

    methods (Access = public)
        function obj = MAT_IronAnalytic2(region, regionNumbers, Js, muRel, a)
            obj@MAT_Magnetic(region, regionNumbers);
            obj.setLinear(false);
            obj.setConductivity(1e7);
            obj.setDensity(7800);
            obj.Js = Js;
            obj.a = a;
            obj.setRelativePermeability(muRel);
            obj.Hvalues = linspace(0, 1e5, 1e3);
            Ha = obj.Mu0.*obj.Hvalues.*(muRel-1)/obj.Js;
            obj.Bvalues = obj.Mu0*obj.Hvalues + obj.Js.*(Ha+1-sqrt((Ha+1).^2 - 4*Ha*(1-a)))/(2*(1-a));
            obj.fitHBspline(false);
        end
    end
end