classdef MAT_BrauerIron < MAT_Magnetic
    properties
        k1 = 0.3774;
        k2 = 2.970;
        k3 = 388.33;
        Bclip = 10;
        muClip;
    end

    methods (Access = public)
        function obj = MAT_BrauerIron(region, regionNumbers, args)
            arguments
                region 
                regionNumbers 
                args.k1 = 0.3774;
                args.k2 = 2.970;
                args.k3 = 388.33;
            end
            obj@MAT_Magnetic(region, regionNumbers);
            obj.k1 = args.k1;
            obj.k2 = args.k2;
            obj.k3 = args.k3;
            obj.setLinear(false);
            obj.setConductivity(1e7);
            obj.setDensity(7800);
            obj.correctBclip();
            
        end
        % Calculate the magetic flux density, where a further decreasing of
        % the differential permeability is not physical (Bclip)
        % permeabilities higher than Bclip will increase linearly with mu0
        function correctBclip(obj)
            b = 0:0.001:3;
            h = b.*obj.getNuNonlinear(b);
            mudiff = gradient(b, h);
            obj.Bclip = b(find(mudiff<obj.Mu0, 1));
            obj.muClip = obj.getPermeability(obj.Bclip);
            obj.Bvalues = linspace(0,obj.Bclip, 50);
            obj.Hvalues = obj.Bvalues.*obj.getReluctivity(obj.Bvalues);
        end

        function nu = getNuNonlinear(obj, B)
            nu = obj.k1*exp(obj.k2.*B.^2) + obj.k3;
            % correction for too high unphysical values (mu continues linearly)
            nu(B>obj.Bclip) = (B(B>obj.Bclip)-obj.Bclip.*(1-obj.Mu0./obj.muClip))./(B(B>obj.Bclip).*obj.Mu0);
        end
        function mu = getMuNonlinear(obj, B)
            mu = 1./obj.getNuNonlinear(B);
        end

        function d2nudB2 = getd2nudB2(obj, B)
            d2nudB2 = 2*obj.k1.*obj.k2.*exp(obj.k2.*B.^2) + 4*B.^2.*obj.k1.*obj.k2.^2.*exp(obj.k2.*B.^2);

            B2correct = B(B>obj.Bvalues(end));
            d2nudB2(B>obj.Bvalues(end)) = -2*(obj.Bvalues(end)-obj.Mu0*obj.Hvalues(end))/obj.Mu0./B2correct.^3;         
        end

        function nuPrime = getNuPrimeNonlinear(obj, B)
            nuPrime = 2*B.*obj.k1.*obj.k2.*exp(obj.k2.*B.^2);

            B2correct = B(B>obj.Bvalues(end));
            nuPrime(B>obj.Bvalues(end)) = (obj.Bvalues(end)-obj.Mu0*obj.Hvalues(end))/obj.Mu0./B2correct.^2; 
        end
    end
end