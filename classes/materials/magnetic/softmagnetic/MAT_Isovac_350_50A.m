classdef MAT_Isovac_350_50A < MAT_Magnetic

    methods (Access = public)
        function obj = MAT_Isovac_350_50A(region, number, args)
            arguments
                region 
                number 
                args.LaminationThickness = 0.5e-3;
                args.FillFactor = 0.95;
            end
            obj@MAT_Magnetic(region, number, "LaminationThickness", args.LaminationThickness, "FillFactor", args.FillFactor);
            obj.setRelativePermeability(6000);
            obj.setConductivity(1/(45*1e-8));
            obj.setPlotColor([0.75, 0.75, 0.75]);
            obj.setDensity(7650);
            obj.setLinear(false);
            % Values for 50Hz
            obj.Hvalues = [0, 30.0140380859375,41.5246841755319,49.5287306765293,56.4646619431516,63.0597053690160,69.7286078270446,76.8758895549368,84.9378869888630,94.7327309466423,108.231889440658,128.923781374668,164.648827086104,242.280351354721,492.355671334774,1426.04746717088,3671.13478640293,7227.39037047041,12245.8275328291,19812.4013048537]; 
            obj.Bvalues = [0, 0.0999688798656897,0.199989650838180,0.299940369685071,0.399925915919974,0.499874719748395,0.599892037745495,0.699862779745967,0.799841060985896,0.899806635835169,0.999860171820808,1.09984389008377,1.19973349798968,1.29969296213424,1.40001035442933,1.49937620322246,1.59969611887722,1.70001699032395,1.80020317143495,1.90043673438907];
            
            obj.fitHBspline(true);
        end
    end
end