classdef CPL_HarmonicMortaring_OPT < OPT_Element & CPL_HarmonicMortaring

    properties
        RadiusName
        ControlPointsSide1;
        ControlPointsSide2;
    end

    methods
        function obj = CPL_HarmonicMortaring_OPT(region1, sides1, region2, sides2, args)
            arguments
                region1 {mustBeA(region1, {'IGA_Region', 'FEM_Region'})};
                sides1 (1,:) double;
                region2 {mustBeA(region2, {'IGA_Region', 'FEM_Region'})};
                sides2 (1,:) double;
                args.MaterialParameter = 1/(4*pi*1e-7);
                args.nGaussPoints = [];
                args.tolerance = 1e-10;
            end
            unpackedargs = namedargs2cell(args);
            obj@CPL_HarmonicMortaring(region1, sides1, region2, sides2, unpackedargs{:});
            if isa(obj.Region1, "IGA_Region_OPT")
                obj.ControlPointsSide1 = obj.CouplingInterface1.getCouplingControlPoints();
            end
            if isa(obj.Region2, "IGA_Region_OPT")
                obj.ControlPointsSide2 = obj.CouplingInterface2.getCouplingControlPoints();
            end
        end

        function optimizationUpdate(obj, x)
            mytimer("Coupling-Update", "start");
            if isa(obj.Region1, "IGA_Region_OPT")
                ControlPoints1 = obj.CouplingInterface1.getCouplingControlPoints();
                if any(ControlPoints1 ~= obj.ControlPointsSide1, "all")
                    angles1 = atan2(ControlPoints1(:,2), ControlPoints1(:,1));
                    angles2 = atan2(obj.ControlPointsSide1(:,2), obj.ControlPointsSide1(:,1));
                    if any(abs(angles2-angles1) > 1e-10)
                        warning('CPL_HarmonicMortaring_OPT: The coupling interface 1 changed its mapping! This might result in wrong gradients!');
                    end
                    mytimer("Coupling-Update1", "start");
                    nNodes = size(obj.CouplingInterface1.BoundarySpace.shape_functions, 1);
                    obj.CouplingInterface1.generateSpacesAndMeshes([nNodes, nNodes]);
                    obj.CouplingInterface1.generateCouplingMatrices();
                    obj.ControlPointsSide1 = ControlPoints1;
                    mytimer("Coupling-Update1", "stop");
                end
            end
            if isa(obj.Region2, "IGA_Region_OPT")
                ControlPoints2 = obj.CouplingInterface2.getCouplingControlPoints();
                if any(ControlPoints2 ~= obj.ControlPointsSide2, "all")
                    angles1 = atan2(ControlPoints2(:,2), ControlPoints2(:,1));
                    angles2 = atan2(obj.ControlPointsSide2(:,2), obj.ControlPointsSide2(:,1));
                    if any(abs(angles2-angles1) > 1e-10)
                        warning('CPL_HarmonicMortaring_OPT: The coupling interface 2 changed its mapping! This might result in wrong gradients!');
                    end
                    mytimer("Coupling-Update2", "start");
                    nNodes = size(obj.CouplingInterface2.BoundarySpace.shape_functions, 1);
                    obj.CouplingInterface2.generateSpacesAndMeshes([nNodes, nNodes]);
                    obj.CouplingInterface2.generateCouplingMatrices();
                    obj.ControlPointsSide2 = ControlPoints2;
                    mytimer("Coupling-Update2", "stop");
                end
            end
            obj.setRotationAngle(obj.Region1.RotationAngle);

            indAngle = findStructName(obj.OptimizationParameters, "RotationAngle");
            if ~isempty(indAngle)
                obj.setRotationAngle(x(indAngle));
            end
            mytimer("Coupling-Update", "stop");
        end

        function r = responses(obj, t, x, y)
            r = zeros(obj.NumberOptimizationResponses, 1);

            a1 = y(obj.a1DOFs);
            lambda = y(obj.couplingDOFs);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(indTorque)
                nu0 = obj.MaterialParameter;
                r(indTorque) = nu0*a1'*obj.CouplingInterface1.CouplingMatrixDer*lambda*obj.Region1.Length*obj.Region1.Symmetry;
            end
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.NumberOptimizationResponses, obj.NumberDOF + obj.NumberDOFext);

            a1 = y(obj.a1DOFs);
            lambda = y(obj.couplingDOFs);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(indTorque)
                nu0 = obj.MaterialParameter;
                drdy(indTorque, :) = nu0*obj.Region1.Length*obj.Region1.Symmetry*...
                    [obj.CouplingInterface1.CouplingMatrixDer*lambda; ...
                    zeros(obj.Region2.NumberDOF, 1); ...
                    obj.CouplingInterface1.CouplingMatrixDer'*a1] ;
            end
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            drdx = sparse(obj.NumberOptimizationResponses, obj.NumberOptimizationParameters);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            indAngle = findStructName(obj.OptimizationParameters, "RotationAngle");
            if ~isempty(indTorque) && ~isempty(indAngle)
                a1 = y(obj.a1DOFs);
                lambda = y(obj.couplingDOFs);
                nu0 = obj.MaterialParameter;
                drdx(indTorque,indAngle) = nu0*a1'*obj.CouplingInterface1.CouplingMatrixDer2*lambda*obj.Region1.Length*obj.Region1.Symmetry;
            end
            indRadius = findStructName(obj.OptimizationParameters, obj.RadiusName);
            if ~isempty(indTorque) && ~isempty(indRadius)
                a1 = y(obj.a1DOFs);
                lambda = y(obj.couplingDOFs);
                nu0 = obj.MaterialParameter;
                R = obj.CouplingInterface1.Radius;
                drdx(indTorque,indRadius) = 1/R*nu0*a1'*obj.CouplingInterface1.CouplingMatrixDer*lambda*obj.Region1.Length*obj.Region1.Symmetry;
            end
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberOptimizationParameters);
            indAngle = findStructName(obj.OptimizationParameters, "RotationAngle");
            if  ~isempty(indAngle)
                a1 = y(obj.a1DOFs);
                lambda = y(obj.couplingDOFs);
                dedx(obj.a1DOFs, indAngle) = obj.Sgn1*obj.CouplingInterface1.CouplingMatrixDer * obj.MaterialParameter * obj.Region1.Length * lambda;
                dedx(obj.couplingDOFs, indAngle) = obj.Sgn1*obj.CouplingInterface1.CouplingMatrixDer' * obj.MaterialParameter * obj.Region1.Length * a1;
            end

            indRadius = findStructName(obj.OptimizationParameters, obj.RadiusName);
            if  ~isempty(indRadius)
                a1 = y(obj.a1DOFs);
                a2 = y(obj.a2DOFs);
                lambda = y(obj.couplingDOFs);
                R = obj.CouplingInterface1.Radius;
                dedx(obj.a1DOFs, indRadius) = 1/R*obj.Sgn1*obj.CouplingInterface1.CouplingMatrix * obj.MaterialParameter * obj.Region1.Length * lambda;
                dedx(obj.a2DOFs, indRadius) = 1/R*obj.Sgn2*obj.CouplingInterface2.CouplingMatrix * obj.MaterialParameter * obj.Region2.Length * lambda;
                dedx(obj.couplingDOFs, indRadius) = 1/R*obj.Sgn1*obj.CouplingInterface1.CouplingMatrix' * obj.MaterialParameter * obj.Region1.Length * a1 + ...
                                                    1/R*obj.Sgn2*obj.CouplingInterface2.CouplingMatrix' * obj.MaterialParameter * obj.Region2.Length * a2;
            end
        end

        function addOptimizationRadius(obj, name, initVal, minVal, maxVal)
            obj.addOptimizationParameter(name, initVal, minVal, maxVal);
            obj.RadiusName = name;
        end

        function plotFunction(obj, x, optimValues, state)
            % do nothing
        end
    end
end

