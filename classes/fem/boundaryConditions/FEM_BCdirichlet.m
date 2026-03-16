
classdef FEM_BCdirichlet < FEM_BC & BC_Dirichlet
    properties (Access = public)
        
    end

    methods (Access = public)
        function obj = FEM_BCdirichlet(parentElement, boundaryNumbers, args)
            arguments
                parentElement FEM_Region;
                boundaryNumbers 
                args.Value (1,1) double = 0;       % only constant values so far
                args.DerValue (1,1) double = 0;    % only constant values so far
            end
            dDOFs = parentElement.getBoundaryDOFs(boundaryNumbers);
            
            obj@BC_Dirichlet(parentElement, dDOFs, "Value", args.Value, "DerValue", args.DerValue);
            obj.BoundaryNumbers = boundaryNumbers;
            obj.PlotColor = TUDa_getColor("2b");
        end
    end
end