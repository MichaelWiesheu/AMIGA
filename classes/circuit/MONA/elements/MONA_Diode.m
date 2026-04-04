classdef MONA_Diode < MONA_Element
    properties
        Is, Vth, Rpar;
    end

    methods
        function obj = MONA_Diode(args)
            arguments
                args.Is =  1e-14;
                args.Vth = 2.5e-2;
                args.Rpar = 1e12;
            end
            obj.NumberDOF = 1;
            obj.Is = args.Is;
            obj.Vth = args.Vth;
            obj.Rpar = args.Rpar;
        end

        %%%%%%%% element equations
        % 0 = AD*iD
        % AD'Psi_dot = uD
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(3,3);
            Mlin = sparse(3,3);
            Mlin(3,1) = 1;
            Mlin(3,2) = -1;
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(3,3);
            Klin = sparse(3,3);
            Klin(3,3) = 1;
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            v = y(3);
            I = obj.Is*(exp(v/obj.Vth) -1) + v/obj.Rpar;
            Fnonlin = [I ; -I; 0] ;
            Flin = sparse(3,1);
        end

        function J = JacobianMatrix(obj, t, y)
            v = y(3);
            geq = (obj.Is*exp((v)/obj.Vth))/obj.Vth + 1/obj.Rpar;
            J = sparse(3,3);
            J(1,3) = geq;
            J(2,3) = -geq;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            uD = obj.A'*ysprime(1:2,:);
            % uD = ys(3,:);
            obj.Solution.Voltage = uD;
            obj.Solution.Current = obj.Is*(exp(uD/obj.Vth) -1) + uD/obj.Rpar;
            obj.Solution.PowerLoss = -obj.Solution.Voltage.*obj.Solution.Current;
        end

        function plotSolution(obj)
            figure()
            sgt = sgtitle(obj.Name);
            sgt.Interpreter = "none";
            subplot(2,1,1)
            plot(obj.Solution.Time, obj.Solution.Voltage, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            title("Voltage")
            grid on
            subplot(2,1,2)
            plot(obj.Solution.Time, obj.Solution.Current, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Current (A)")
            xlabel("Time (s)")
            title("Current")
            grid on
        end
    end
end

