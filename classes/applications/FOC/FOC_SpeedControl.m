classdef FOC_SpeedControl < EQS_Element
    properties
        OmegaRef;
        Kp_omega, Ki_omega;
    end

    methods
        function obj = FOC_SpeedControl(omega_ref, args)
            arguments
                omega_ref
                args.Kp_omega = 1;
                args.Ki_omega = 50;
            end
            obj.OmegaRef = omega_ref;
            obj.Kp_omega = args.Kp_omega;
            obj.Ki_omega = args.Ki_omega;
            obj.NumberDOF = 2; % E_omega, T_ref
        end

        %%%%%%%% element equations
        % E_omega_dot = omega_ref - omega               E_omega_dot - omega_ref + omega = 0
        % T_ref = Kp E_omega_dot + Ki E_omega           T_ref - Kp E_omega_dot - Ki E_omega = 0
        % 
        % where E_omega_dot = e_omega
        % omega set externally
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Mlin(1, 1) = 1;
                Mlin(2, 1) = -obj.Kp_omega;
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Klin(2, 1) = -obj.Ki_omega;
                Klin(2, 2) = 1;
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin(1) = - obj.OmegaRef(t);
            Flin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        %%%%%%%% postprocessing
        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.OmegaRef = obj.OmegaRef(ts);
            obj.Solution.ErrorInt = ys(1, :);
            obj.Solution.TorqueRef = ys(2, :);
        end

        function plotSolution(obj)
            figure("Name", "Speed Controller")
            subplot(2,1,1)
            hold on
            plot(obj.Solution.Time, obj.Solution.Omega, "Color", TUDa_getColor("1b"), LineWidth=0.5, LineStyle="-");
            plot(obj.Solution.Time, obj.Solution.OmegaRef, "Color", TUDa_getColor("3b"), LineWidth=0.5, LineStyle="-");
            ylabel("Omega (rad/s)")
            xlabel("Time (s)")
            legend(["Omega", "Omega Ref"]);
            grid on
            subplot(2,1,2)
            hold on
            plot(obj.Solution.Time, obj.Solution.Torque, "Color", TUDa_getColor("1b"), LineWidth=0.5, LineStyle="-");
            plot(obj.Solution.Time, obj.Solution.TorqueRef, "Color", TUDa_getColor("3b"), LineWidth=0.5, LineStyle="-");
            ylabel("Torque (Nm)")
            xlabel("Time (s)")
            legend(["Torque", "Torque Ref"]);
            grid on
        end
    end
end

