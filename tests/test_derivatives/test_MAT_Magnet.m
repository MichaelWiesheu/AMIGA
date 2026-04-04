classdef test_MAT_Magnet < handle
    properties
        IsLinearMAG = true;
        Mu0 = 4*pi*1e-7;
        MuRel = 1.05;
        Bvalues, Hvalues;
        Remanence = 1.5;
        Coercivity;
        MagnetizationDirection = 0.1;
    end

    methods (Access = public)
        function obj = test_MAT_Magnet(Br, Angle)
            obj.Remanence = Br;
            obj.MagnetizationDirection = Angle;
            obj.Coercivity = obj.Remanence/(obj.MuRel*obj.Mu0);
        end

        function mu = getPermeability(obj, B)
            arguments
                obj 
                B = 0;
            end
            if obj.IsLinearMAG
                mu = obj.MuRel*obj.Mu0*ones(size(B));
            end
        end

        function nu = getReluctivity(obj, B)
            arguments
                obj 
                B = 0;
            end
            if obj.IsLinearMAG
                nu = 1/(obj.MuRel*obj.Mu0)*ones(size(B));
            else
                nu = 1./obj.getPermeability(B);
            end
        end

        function nuPrime = getNuPrime(obj, B)
            if obj.IsLinearMAG
                nuPrime = zeros(size(B));
            end
        end

        function d2nudB2 = getd2nudB2(obj, B)
            if obj.IsLinearMAG
                d2nudB2 = zeros(size(B));
            end
        end
    end
end