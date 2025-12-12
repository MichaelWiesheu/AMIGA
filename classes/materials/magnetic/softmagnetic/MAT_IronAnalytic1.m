classdef MAT_IronAnalytic1 < MAT_Magnetic
    properties
        Js = 1.5;
    end

    methods (Access = public)
        function obj = MAT_IronAnalytic1(region, regionNumbers, Js, muRel, args)
            arguments
                region 
                regionNumbers 
                Js 
                muRel 
                args.RelativePermeability = 1;
                args.Conductivity = 0;
                args.IsLinear (1,1) logical = true;
                args.LaminationThickness = 0;
                args.FillFactor = 1;
            end
            args = namedargs2cell(args);
            obj@MAT_Magnetic(region, regionNumbers, args{:});
            obj.setLinear(false);
            obj.setConductivity(1e7);
            obj.setDensity(7800);
            obj.Js = Js;
            obj.setRelativePermeability(muRel);
            obj.Hvalues = linspace(0, 1e5, 1e3);
            obj.Bvalues = obj.Mu0*obj.Hvalues + (2*obj.Js)./pi* atan(pi*(obj.RelativePermeability-1)*obj.Mu0.*obj.Hvalues/(2*obj.Js));
            obj.fitHBspline(false);
        end
    end
end