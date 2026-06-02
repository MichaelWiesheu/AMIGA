classdef FOC_VoltageSet < EQS_Element
    properties (Access = public)
        UVWelement;
        Symmetry=2;
    end

    methods
        function obj = FOC_VoltageSet(UVWelement, SourceU, SourceV, SourceW)
            obj.NumberDOF = 0;
            obj.addExternalElement(UVWelement);
            obj.addExternalElement(SourceU);
            obj.addExternalElement(SourceV);
            obj.addExternalElement(SourceW);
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
            Fnonlin(4) = -Uu/obj.Symmetry;
            Fnonlin(5) = -Uv/obj.Symmetry;
            Fnonlin(6) = -Uw/obj.Symmetry;
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            J(4,1) = -1/obj.Symmetry;
            J(5,2) = -1/obj.Symmetry;
            J(6,3) = -1/obj.Symmetry;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Vu = ys(1, :);
            obj.Solution.Vv = ys(2, :);
            obj.Solution.Vw = ys(3, :);
        end
    end
end