classdef MAT_Mechanical < MAT
    properties
        IsLinearMECH = true;
        PoissonRatio;
        YoungsModulus;
        Type;
        % StressValues, StrainValues;
        % SEspline, SEsplineDer, SEsplineInt;
    end

    methods
        function obj = MAT_Mechanical(region, regionNumbers, args)
            arguments
                region {mustBeA(region, {'IGA_RegionMechanical', 'FEM_RegionMechanical'})};
                regionNumbers;
                args.CostPerKG = 0;
                args.Density = 0;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7, 0.7, 0.7];
                args.PoissonRatio = 0.3;
                args.ElasticityModulus = 200e6;
                args.Type {mustBeMember(args.Type, ["PlaneStress", "PlaneStrain"])} = "PlaneStress"; 
            end
            obj@MAT(region, regionNumbers, "CostPerKG", args.CostPerKG, "Density", args.Density, "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor);

            obj.setPoissonRatio(args.PoissonRatio);
            obj.setYoungsModulus(args.ElasticityModulus);
            obj.setType(args.Type);
        end

        function E = getYoungsModulus(obj)
            E = obj.YoungsModulus;
        end

        function E = setYoungsModulus(obj, E)
            obj.YoungsModulus = E;
        end
        
        function nu = getPoissonRatio(obj)
            nu = obj.PoissonRatio;
        end

        function nu = setPoissonRatio(obj, nu)
            obj.PoissonRatio = nu;
        end

        function setLinear(obj, trueFalse)
            obj.IsLinearMECH = trueFalse;
        end

        function setType(obj, type)
            arguments
                obj 
                type {mustBeMember(type, ["PlaneStress", "PlaneStrain"])}; 
            end
            obj.Type = type;
        end

        function C = getC(obj)
            nu = obj.getPoissonRatio();
            E = obj.getYoungsModulus();
            if obj.Type == "PlaneStress"
                C = E/(1-nu^2)* [1, nu, 0; nu, 1, 0; 0, 0, (1-nu)/2];
            elseif obj.Type == "PlaneStrain"
                C = E/((1+nu)*(1-2*nu)) * [1-nu, nu, 0; nu, 1-nu, 0; 0, 0, (1-2*nu)/2];
            end
        end

        function stress = getStress(obj, strain)
            arguments
                obj 
                strain (3, :) double;
            end
            C = obj.getC();
            stress = tensorprod(C, strain, 2, 1);
        end

        function postprocess(obj, t, y, yprime)
            obj.Solution.Time = t;
            obj.Solution.Values = y;
        end

        function fitSEspline(obj)
            obj.SEspline = pchip(obj.StressValues, obj.StrainValues);
            obj.SEsplineDer = fnder(obj.SEspline);
            obj.SEsplineInt = fnint(obj.SEspline);
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.Space.ndof, obj.Space.ndof);
            Mlin = sparse(obj.Space.ndof, obj.Space.ndof);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.Space.ndof, obj.Space.ndof);
            if obj.IsLinearMECH
                if nargout == 2
                    C = obj.getC();
                    Klin = obj.Mesh.length*int_ev_C_eu(obj.Space, obj.Space, obj.Mesh, C);
                end
            else
                error("nonlinear material not yet implemented")
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = zeros(obj.Space.ndof, 1);
            Flin = zeros(obj.Space.ndof, 1);
            for iExc = 1:numel(obj.Excitations)
                Exc = obj.Excitations(iExc).Excitation;
                if nargout == 2
                    [Fnonlin_exc, Flin_exc] = Exc.getEXCvalues(t);
                    Fnonlin(Exc.LocalIndices) = Fnonlin(Exc.LocalIndices) + Fnonlin_exc;
                    Flin(Exc.LocalIndices) = Flin(Exc.LocalIndices) + Flin_exc;
                else
                    Fnonlin_exc = Exc.getEXCvalues(t);
                    Fnonlin(Exc.LocalIndices) = Fnonlin(Exc.LocalIndices) + Fnonlin_exc;
                end
            end
        end

        function J = JacobianMatrix(obj, t, y)
            if obj.IsLinearMECH
                J = sparse(obj.Space.ndof, obj.Space.ndof);
            else
                error("Nonlinear material not yet implemented")
            end
        end
    end
end