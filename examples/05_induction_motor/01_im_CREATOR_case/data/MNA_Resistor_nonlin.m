% simple nonlinear version of resistor, such that updated resistance is directly used in the solver

classdef MNA_Resistor_nonlin < MNA_Resistor
    methods
        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Klin = sparse(2, 2);
            Knonlin = obj.Conductance* [1, -1; -1, 1];
        end

        function updateResistance(obj, R)
            obj.Resistance = R;
            obj.Conductance = 1/R;
        end
    end
end

