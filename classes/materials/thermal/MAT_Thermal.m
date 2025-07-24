classdef MAT_Thermal < handle
    properties (Access = protected)
        IsLinearTH=true;
        Cp
        Kappa
        alpha;
        sigma0;
        Tref = 293.15;
    end

    methods (Access = public)
        function Cp = getCp(obj)
            Cp = obj.Cp;
        end
        function cp = setCp(obj, cp)
            obj.Cp = cp;
        end
        
        function kappa = getKappa(obj)
            kappa = obj.Kappa;
        end
        function kappa = setKappa(obj, kappa)
            obj.Kappa = kappa;
        end
        function sigT = getSigmaOfT(obj, T)
            % http://hyperphysics.phy-astr.gsu.edu/hbase/Tables/rstiv.html
            rho0 = 1/obj.sigma0;
            sigT = 1./(rho0*(1+obj.alpha*(T-obj.Tref)));
        end
    end
end