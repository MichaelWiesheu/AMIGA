classdef test_MAT_M27 < handle
    properties
        IsLinearMAG = false;
        Mu0 = 4*pi*1e-7;
        MuRel = 1;
        Bvalues, Hvalues;
        HBspline;
        HBsplineDer;
        HBsplineDer2;
        HBsplineInt;
    end

    methods (Access = public)
        function obj = test_MAT_M27()
            obj.Bvalues = [0.00 ,0.05 ,0.10 ,0.15 ,0.20 ,0.25 ,0.30 ,0.35 ,0.40 ,0.45 ,0.50 ,0.55 ,0.60 ,0.65 ,0.70 ,0.75 ,0.80 ,0.85 ,0.90 ,0.95 ,1.00 ,1.05 ,1.10 ,1.15 ,1.20 ,1.25 ,1.30 ,1.35 ,1.40 ,1.45 ,1.50 ,1.55 ,1.60 ,1.65 ,1.70 ,1.75 ,1.80 ,1.85 ,1.90 ,1.95 ,2.00 ,2.05 ,2.10 ,2.15 ,2.20 ,2.25 ,2.30];
            obj.Hvalues = [0.000000, 17.059828, 25.634971, 31.338354, 35.778997, 39.602124, 43.123143, 46.520439, 49.908177, 53.368284, 56.966318, 60.760271, 64.806105, 69.161803, 73.890922, 79.066315, 84.774676, 91.122722, 98.246299, 106.324591, 115.603417, 126.435124, 139.349759, 155.187082, 175.350538, 202.312017, 240.640455, 299.118027, 394.993386, 561.726177, 859.328763, 1375.466888, 2191.246914, 3328.145908, 4760.506172, 6535.339449, 8788.970657, 11670.804347, 15385.186211, 20246.553031, 26995.131141, 38724.496369, 64917.284463, 101489.309338, 137202.828961, 176835.706764, 216374.283609];
            obj.fitHBspline(false)
        end

        function mu = getPermeability(obj, B)
            arguments
                obj 
                B = 0;
            end
            if obj.IsLinearMAG
                mu = obj.MuRel*obj.Mu0*ones(size(B));
            else
                B(B<=1e-8) = 1e-8; % avoid zero division
                mu = B./ppval(obj.HBspline, B);
                % correct B values higher than measurement (assume behavior like vacuum)
                mu(B>obj.Bvalues(end)) = B(B>obj.Bvalues(end))./((B(B>obj.Bvalues(end))-obj.Bvalues(end))./obj.Mu0 + obj.Hvalues(end));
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
            else
                B(B<=1e-8) = 1e-8; % avoid zero division
                nuPrime = (ppval(obj.HBsplineDer, B).*B - ppval(obj.HBspline, B))./(B.^2);
                % correct B values higher than measurement (assume behavior like vacuum)
                B2correct = B(B>obj.Bvalues(end));
                nuPrime(B>obj.Bvalues(end)) = (obj.Bvalues(end)-obj.Mu0*obj.Hvalues(end))/obj.Mu0./B2correct.^2; 
            end
        end

        function d2nudB2 = getd2nudB2(obj, B)
            if obj.IsLinearMAG
                d2nudB2 = zeros(size(B));
            else
                B(B<=1e-8) = 1e-8; % avoid zero division
                d2nudB2 = (ppval(obj.HBsplineDer2, B).*B.^2 - 2* ppval(obj.HBsplineDer, B).*B  + 2*ppval(obj.HBspline, B))./(B.^3);
                B2correct = B(B>obj.Bvalues(end));
                d2nudB2(B>obj.Bvalues(end)) = -2*(obj.Bvalues(end)-obj.Mu0*obj.Hvalues(end))/obj.Mu0./B2correct.^3; 
            end
        end

        function fitHBspline(obj, extendBH)
            arguments
                obj 
                extendBH (1,1) logical = true
            end
            % extend B and H manually by three linear points for smooth extrapolation of vacuum permeability
            if extendBH
                deltaH = obj.Hvalues(end) - obj.Hvalues(1);
                deltaB = obj.Mu0*deltaH;
                obj.Hvalues = [obj.Hvalues, obj.Hvalues(end) + deltaH*(1:3)];
                obj.Bvalues = [obj.Bvalues, obj.Bvalues(end) + deltaB*(1:3)];
            end
            obj.HBspline = pchip(obj.Bvalues, obj.Hvalues);
            obj.HBsplineDer = fnder(obj.HBspline);
            obj.HBsplineDer2 = fnder(obj.HBsplineDer);
            obj.HBsplineInt = fnint(obj.HBspline);
        end

        function plotCharacteristics(obj)
            figure("Name", "Material Characteristics");
            % B-H curve
            subplot(2,2,1)
            obj.plotBH();
            % B-mu-curve
            subplot(2,2,2)
            obj.plotBMu();
            % B-nu-curve
            subplot(2,2,3)
            obj.plotBNu();
            % B-nuprime-curve
            subplot(2,2,4)
            obj.plotBNuPrime();
        end

        function plotBH(obj)
            b = 0:0.001:max(obj.Bvalues)*1.1;
            h = b./obj.getPermeability(b);
            % B-H curve
            plot(h, b, "Color", "black", LineWidth=1.5)
            hold on
            scatter(obj.Hvalues, obj.Bvalues, "filled", "MarkerEdgeColor","black", "Marker","x","LineWidth",2)
            grid on
            xlabel("H (A/m)")
            ylabel("B (T)")
            title("B-H-curve")
        end

        function plotBMu(obj)
            b = 0:0.001:max(obj.Bvalues)*1.1;
            mur = obj.getPermeability(b)/obj.Mu0;
            plot(b, mur, "Color", "black", LineWidth=1.5)
            hold on
            scatter(obj.Bvalues, obj.Bvalues./obj.Hvalues/obj.Mu0, "filled", "MarkerEdgeColor","black", "Marker","x","LineWidth",2)
            grid on
            xlabel("B (T)")
            ylabel("Mu_r")
            title("B-mu-curve")
        end

        function plotBNu(obj)
            b = 0:0.001:max(obj.Bvalues)*1.1;
            nu = obj.getReluctivity(b);
            plot(b, nu, "Color", "black", LineWidth=1.5)
            hold on
            scatter(obj.Bvalues, obj.Hvalues./obj.Bvalues, "filled", "MarkerEdgeColor","black", "Marker","x","LineWidth",2)
            grid on
            xlabel("B (T)")
            ylabel("Nu ")
            title("B-nu-curve")
        end

        function plotBNuPrime(obj)
            b = 0:0.001:max(obj.Bvalues)*1.1;
            nuP = obj.getNuPrime(b);
            plot(b, nuP, "Color", "black", LineWidth=1.5)
            grid on
            xlabel("B (T)")
            ylabel("dNu/dB ")
            title("B-nu'-curve")
        end
    end
end