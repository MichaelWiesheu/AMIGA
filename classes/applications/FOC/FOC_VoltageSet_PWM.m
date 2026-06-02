classdef FOC_VoltageSet_PWM < EQS_Element
    properties (Access = public)
        UVWelement;
        vDC, rateHz;
        pen = 50;
    end

    methods
        function obj = FOC_VoltageSet_PWM(UVWelement, SourceU, SourceV, SourceW, vDC, SwitchingRate)
            obj.NumberDOF = 0;
            obj.addExternalElement(UVWelement);
            obj.addExternalElement(SourceU);
            obj.addExternalElement(SourceV);
            obj.addExternalElement(SourceW);
            obj.vDC = vDC;
            obj.rateHz = SwitchingRate;
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Uu = y(1);
            Uv = y(2);
            Uw = y(3);

            % UuPWM = obj.vDC .*sign(Uu).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uu)/obj.vDC));
            % UvPWM = obj.vDC .*sign(Uv).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uv)/obj.vDC));
            % UwPWM = obj.vDC .*sign(Uw).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uw)/obj.vDC));
            e = obj.pen;
            UuPWM = obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uu/obj.vDC))) - obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uu/obj.vDC)));
            UvPWM = obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uv/obj.vDC))) - obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uv/obj.vDC)));
            UwPWM = obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uw/obj.vDC))) - obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uw/obj.vDC)));


            Fnonlin(4) = -UuPWM;
            Fnonlin(5) = -UvPWM;
            Fnonlin(6) = -UwPWM;
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);

            Uu = y(1);
            Uv = y(2);
            Uw = y(3);

            % UuPWM = obj.vDC .*sign(Uu).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uu)/obj.vDC));
            % UvPWM = obj.vDC .*sign(Uv).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uv)/obj.vDC));
            % UwPWM = obj.vDC .*sign(Uw).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uw)/obj.vDC));
            e = obj.pen;
            dUuPWM = e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uu/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uu/obj.vDC)) - ...
                     e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uu/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uu/obj.vDC));
            dUvPWM = e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uv/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uv/obj.vDC)) - ...
                     e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uv/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uv/obj.vDC));
            dUwPWM = e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uw/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uw/obj.vDC)) - ...
                     e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uw/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uw/obj.vDC));

            J(4,1) = -dUuPWM;
            J(5,2) = -dUvPWM;
            J(6,3) = -dUwPWM;
            % J(4,1) = -0.5;
            % J(5,2) = -0.5;
            % J(6,3) = -0.5;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Vu = ys(1, :);
            obj.Solution.Vv = ys(2, :);
            obj.Solution.Vw = ys(3, :);
        end
    end
end