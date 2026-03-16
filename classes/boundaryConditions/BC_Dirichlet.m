classdef BC_Dirichlet < BC
    properties (Access = public)
        Value
        ValueDerivative
    end

    methods (Access = public)
        function obj = BC_Dirichlet(parentElement, boundaryDOFs, args)
            arguments
                parentElement 
                boundaryDOFs 
                args.Value = 0;
                args.DerValue = 0;
            end
            obj@BC(parentElement, boundaryDOFs);
            obj.RemoveDOFs = obj.BoundaryDOFs;
            obj.KeepDOFs = setdiff(1:parentElement.NumberDOF, obj.RemoveDOFs);

            obj.Name = "Dirichlet";
            obj.ValueDerivative = args.DerValue;
            obj.Value = args.Value;

            obj.CK = sparse(numel(obj.RemoveDOFs), numel(obj.KeepDOFs));
            obj.CR = sparse(eye(numel(obj.RemoveDOFs)));
        end

        function [b, db] = getBCvalues(obj, t)
            if isa(obj.Value, "function_handle")
                b = ones(numel(obj.RemoveDOFs), 1) * obj.Value(t);
            else
                b = ones(numel(obj.RemoveDOFs), 1) * obj.Value;
            end

            if isa(obj.ValueDerivative, "function_handle")
                db = ones(numel(obj.RemoveDOFs), 1) * obj.ValueDerivative(t);
            else
                db = ones(numel(obj.RemoveDOFs), 1) * obj.ValueDerivative;
            end
        end
    end
end