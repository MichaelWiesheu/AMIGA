classdef FOC_DQ_UVW < EQS_Element
    properties (Access = public)
        DQelement;
        Rotation;
        ZeroPhase;
        PP;
        thetaDOF;
        vdDOF, vqDOF;
        VuDOF, VvDOF, VwDOF;
    end

    methods
        function obj = FOC_DQ_UVW(DQelement, Rotation, args)
            arguments
                DQelement
                Rotation
                args.PP = 2;
                args.ZeroPhase = 0;
            end
            obj.NumberDOF = 3;
            obj.addExternalElement(DQelement, [3,4]);
            thetaDof = Rotation.NumberDOF-1;
            obj.addExternalElement(Rotation, thetaDof);
            obj.DQelement = DQelement;
            obj.vdDOF = 1;
            obj.vqDOF = 2;
            obj.thetaDOF = 3;
            obj.VuDOF = 4;
            obj.VvDOF = 5;
            obj.VwDOF = 6;
            obj.PP = args.PP;
            obj.ZeroPhase = args.ZeroPhase;
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            pp = obj.PP;
            theta = y(obj.thetaDOF);
            Knonlin(obj.VuDOF, obj.vdDOF) =  cos(pp*(theta-obj.ZeroPhase));
            Knonlin(obj.VuDOF, obj.vqDOF) = -sin(pp*(theta-obj.ZeroPhase));
            Knonlin(obj.VvDOF, obj.vdDOF) =  cos(pp*(theta-obj.ZeroPhase)-2*pi/3);
            Knonlin(obj.VvDOF, obj.vqDOF) = -sin(pp*(theta-obj.ZeroPhase)-2*pi/3);
            Knonlin(obj.VwDOF, obj.vdDOF) =  cos(pp*(theta-obj.ZeroPhase)-4*pi/3);
            Knonlin(obj.VwDOF, obj.vqDOF) = -sin(pp*(theta-obj.ZeroPhase)-4*pi/3);
            Knonlin(obj.VuDOF, obj.VuDOF) = -1;
            Knonlin(obj.VvDOF, obj.VvDOF) = -1;
            Knonlin(obj.VwDOF, obj.VwDOF) = -1;

            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            pp = obj.PP;
            theta = y(obj.thetaDOF);
            vd = y(obj.vdDOF);
            vq = y(obj.vqDOF);
            J(obj.VuDOF, obj.thetaDOF) = -pp*sin(pp*(theta-obj.ZeroPhase))*vd - pp*cos(pp*(theta-obj.ZeroPhase))*vq;
            J(obj.VvDOF, obj.thetaDOF) = -pp*sin(pp*(theta-obj.ZeroPhase)-2*pi/3)*vd - pp*cos(pp*(theta-obj.ZeroPhase)-2*pi/3)*vq;
            J(obj.VwDOF, obj.thetaDOF) = -pp*sin(pp*(theta-obj.ZeroPhase)-4*pi/3)*vd - pp*cos(pp*(theta-obj.ZeroPhase)-4*pi/3)*vq;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Vd = ys(obj.vdDOF, :);
            obj.Solution.Vq = ys(obj.vqDOF, :);
            obj.Solution.Vu = ys(obj.VuDOF, :);
            obj.Solution.Vv = ys(obj.VvDOF, :);
            obj.Solution.Vw = ys(obj.VwDOF, :);
        end

        function plotSolution(obj)
            figure()
            subplot(2,1,1)
            hold on
            plot(obj.Solution.Time, obj.Solution.Vd, "Color", TUDa_getColor("1b"), LineWidth=0.5, LineStyle="--");
            plot(obj.Solution.Time, obj.Solution.Vq, "Color", TUDa_getColor("3b"), LineWidth=0.5, LineStyle="--");
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            legend(["VdRef", "VqRef"]);
            grid on

            subplot(2,1,2)
            hold on
            plot(obj.Solution.Time, obj.Solution.Vu, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            plot(obj.Solution.Time, obj.Solution.Vv, "Color", TUDa_getColor("3b"), LineWidth=1.5);
            plot(obj.Solution.Time, obj.Solution.Vw, "Color", TUDa_getColor("5b"), LineWidth=1.5);
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            legend(["Vu", "Vv", "Vw"]);
            grid on
        end
    end
end