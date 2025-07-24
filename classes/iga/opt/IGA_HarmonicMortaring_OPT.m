classdef IGA_HarmonicMortaring_OPT < OPT_Element & IGA_HarmonicMortaring

    methods
        function obj = IGA_HarmonicMortaring_OPT(region1, sides1, region2, sides2)
            obj@IGA_HarmonicMortaring(region1, sides1, region2, sides2)
        end

        function optimizationUpdate(obj, x)
            % Coupling interface must not change!!
            % change of coupling matrices is not included here
            % update only for postprocessing maxwell stress tensor!
            obj.CouplingInterface1.generateSpacesAndMeshes();
            obj.CouplingInterface2.generateSpacesAndMeshes();
        end

        function r = responses(obj, t, x, y)
            r = zeros(obj.NumberOptimizationResponses, 1);

            a2 = y(obj.a2DOFs);
            lambda = y(obj.couplingDOFs);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(indTorque)
                nu0 = obj.MaterialParameter;
                r(indTorque) = -nu0*a2'*obj.CouplingInterface2.CouplingMatrixDer*lambda*obj.Region2.Length;
            end
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.NumberOptimizationResponses, obj.NumberDOF + obj.NumberDOFext);

            a2 = y(obj.a2DOFs);
            lambda = y(obj.couplingDOFs);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(indTorque)
                nu0 = obj.MaterialParameter;
                drdy(indTorque, :) = -nu0*[sparse(obj.Region1.NumberDOF, 1); ...
                    obj.CouplingInterface2.CouplingMatrixDer*lambda; ...
                    obj.CouplingInterface2.CouplingMatrixDer'*a2] *obj.Region2.Length;
            end
        end

        function Lx = function_Lx(obj, t, x, y, z)
            Lx = zeros(obj.NumberOptimizationResponses, obj.NumberOptimizationParameters);
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            drdx = sparse(obj.NumberOptimizationResponses, obj.NumberOptimizationParameters);
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberOptimizationParameters);
        end

        function plotFunction(obj, x, optimValues, state)
            % do nothing
        end
    end
end

