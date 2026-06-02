classdef FOC_CurrentSet < EQS_Element
    properties (Access = public)
        UVWelement;
        VoltageU;
        VoltageV;
        VoltageW;
        CurrentPI;
    end

    methods
        function obj = FOC_CurrentSet(DQelement, CurrentPI)
            obj.NumberDOF = 0;
            obj.addExternalElement(DQelement);
            obj.addExternalElement(CurrentPI, 1:2);
            obj.CurrentPI = CurrentPI;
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
            Id = y(1);
            Iq = y(2);
            Fnonlin(3) = Id;
            Fnonlin(4) = Iq;
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            J(3,1) = 1;
            J(4,2) = 1;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Id = ys(1, :);
            obj.Solution.Iq = ys(2, :);
            obj.CurrentPI.Solution.Id = ys(1, :);
            obj.CurrentPI.Solution.Iq = ys(2, :);
        end
    end
end