classdef FOC_CurrentExtract < EQS_Element
    properties (Access = public)

    end

    methods
        function obj = FOC_CurrentExtract(PhaseU, PhaseV, PhaseW)
            obj.NumberDOF = 3;
            obj.addExternalElement(PhaseU);
            obj.addExternalElement(PhaseV);
            obj.addExternalElement(PhaseW);
        end

        %%%%%%%% element equations
        % iu = y(1)
        % iv = y(2)
        % iw = y(3)
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin(4,1) = 1;
            Klin(4,4) = -1;
            Klin(5,2) = 1;
            Klin(5,5) = -1;
            Klin(6,3) = 1;
            Klin(6,6) = -1;
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Iu = ys(1, :);
            obj.Solution.Iv = ys(2, :);
            obj.Solution.Iw = ys(3, :);
        end
    end
end