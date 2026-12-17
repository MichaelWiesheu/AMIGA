classdef FOC_SpeedSet < EQS_Element
    properties (Access = public)
        OmegaDOF;
        SpeedControl;
        Rotation;
    end

    methods
        function obj = FOC_SpeedSet(SpeedControl, Rotation)
            obj.NumberDOF = 0;
            obj.addExternalElement(SpeedControl, 1);
            obj.addExternalElement(Rotation);
            obj.SpeedControl = SpeedControl;
            obj.Rotation = Rotation;
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin(1, end) = 1;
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
            obj.SpeedControl.Solution.Omega = ys(end, :);
            obj.SpeedControl.Solution.Torque = obj.Rotation.Solution.Torque;
        end
    end
end