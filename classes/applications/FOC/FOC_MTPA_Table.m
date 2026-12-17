classdef FOC_MTPA_Table < EQS_Element
    properties
        SpeedController;
        IdSpline, IdSplineDer;
        IqSpline, IqSplineDer;
    end

    methods
        function obj = FOC_MTPA_Table(speedController, TrefValues, IdValues, IqValues)
            arguments
                speedController;
                TrefValues;
                IdValues;
                IqValues;
            end
            obj.SpeedController = speedController;
            obj.addExternalElement(speedController, 2);

            obj.IdSpline = pchip(TrefValues, IdValues);
            obj.IdSplineDer = fnder(obj.IdSpline);
            obj.IqSpline = pchip(TrefValues, IqValues);
            obj.IqSplineDer = fnder(obj.IqSpline);
            obj.NumberDOF = 2; %id_ref, iq_ref
        end

        %%%%%%%% element equations
        % (external) Torque = y(1)
        % id_ref = MTPA(T)                  id_ref - MTPA(T) = 0
        % iq_ref = MTPA(T)                  iq_ref - MTPA(T) = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Klin(2, 2) = 1;
                Klin(3, 3) = 1;
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Tref =  y(1);
            id_ref = ppval(obj.IdSpline, Tref);
            iq_ref = ppval(obj.IqSpline, Tref);
           
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin(2) = -id_ref;
            Fnonlin(3) = -iq_ref;

            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            J = zeros(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Tref =  y(1);
            J(2, 1) = -ppval(obj.IdSplineDer, Tref);
            J(3, 1) = -ppval(obj.IqSplineDer, Tref);
        end

        %%%%%%%% postprocessing
        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.TorqueRef = ys(1, :);
            obj.Solution.IdRef = ys(2, :);
            obj.Solution.IqRef = ys(3, :);
        end

        function plotSolution(obj)
            figure("Name", "Torque MTPA")
            subplot(2,1,1)
            hold on
            plot(obj.Solution.Time, obj.Solution.IdRef, "Color", TUDa_getColor("1b"), LineWidth=0.5, LineStyle="--");
            plot(obj.Solution.Time, obj.Solution.IqRef, "Color", TUDa_getColor("3b"), LineWidth=0.5, LineStyle="--");
            ylabel("Current (A)")
            xlabel("Time (s)")
            legend(["IdRef", "IqRef"]);
            grid on

            subplot(2,1,2)
            hold on
            plot(obj.Solution.Time, obj.Solution.TorqueRef, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Torque Reference (Nm)")
            xlabel("Time (s)")
            legend(["Torque Reference"]);
            grid on
        end

        function plotMTPA(obj, args)
            arguments
                obj 
                args.TorqueRef = linspace(-1,1,100);
            end
            figure("Name", "Torque MTPA")
            subplot(2,1,1)
            hold on
            id = ppval(obj.IdSpline, args.TorqueRef);
            iq = ppval(obj.IqSpline, args.TorqueRef);
            plot(id, iq, "Color", TUDa_getColor("1b"), LineWidth=1.5, LineStyle="--");
            xlabel("id (A)")
            ylabel("iq (A)")
            grid on
            legend("Reference Torque")

            subplot(2,1,2)
            hold on
            plot(args.TorqueRef, id, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            plot(args.TorqueRef, iq, "Color", TUDa_getColor("5b"), LineWidth=1.5);
            ylabel("Torque Reference (Nm)")
            xlabel("Reference Current (A)")
            legend(["id", "iq"]);
            grid on
        end
    end
end

