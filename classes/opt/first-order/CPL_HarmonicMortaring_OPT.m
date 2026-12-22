% CPL_HarmonicMortaring_OPT: extension of CPL_HarmonicMortaring for optimization
%
% Copyright (C) 2026 Michael Wiesheu
%
%    This program is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.

%    This program is distributed in the hope that it will be useful, 
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with this program.  If not, see <http://www.gnu.org/licenses/>.


classdef CPL_HarmonicMortaring_OPT < OPT_Element & CPL_HarmonicMortaring

    properties
        RadiusName
        QuadPointsSide1;
        QuadPointsSide2;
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
                obj.QuadPointsSide1 = obj.CouplingInterface1.BoundaryMesh.geo_map;
            end
            if isa(obj.Region2, "IGA_Region_OPT")
                obj.QuadPointsSide2 = obj.CouplingInterface2.BoundaryMesh.geo_map;
            end
        end

        function optimizationUpdate(obj, x)
            mytimer("Coupling-Update", "start");
            if isa(obj.Region1, "IGA_Region_OPT")
                QuadPoints1 = obj.CouplingInterface1.BoundaryMesh.geo_map;
                if any(QuadPoints1 ~= obj.QuadPointsSide1, "all")
                    angles1 = atan2(QuadPoints1(2,:,:), QuadPoints1(1,:,:));
                    angles2 = atan2(obj.QuadPointsSide1(2,:,:), obj.QuadPointsSide1(1,:,:));
                    if any(abs(angles2-angles1) > 1e-10)
                        warning('CPL_HarmonicMortaring_OPT: The coupling interface 1 changed its mapping! This might result in wrong gradients!');
                    end
                    mytimer("Coupling-Update1", "start");
                    nQuad = size(obj.CouplingInterface1.BoundarySpace.shape_functions, 1);
                    obj.CouplingInterface1.generateSpacesAndMeshes([nQuad, nQuad]);
                    obj.CouplingInterface1.generateCouplingMatrices();
                    obj.QuadPointsSide1 = QuadPoints1;
                    mytimer("Coupling-Update1", "stop");
                end
            end
            if isa(obj.Region2, "IGA_Region_OPT")
                QuadPoints2 = obj.CouplingInterface2.BoundaryMesh.geo_map;
                if any(QuadPoints2 ~= obj.QuadPointsSide2, "all")
                    angles1 = atan2(QuadPoints2(2,:,:), QuadPoints2(1,:,:));
                    angles2 = atan2(obj.QuadPointsSide2(2,:,:), obj.QuadPointsSide2(1,:,:));
                    if any(abs(angles2-angles1) > 1e-10)
                        warning('CPL_HarmonicMortaring_OPT: The coupling interface 2 changed its mapping! This might result in wrong gradients!');
                    end
                    mytimer("Coupling-Update2", "start");
                    nQuad = size(obj.CouplingInterface2.BoundarySpace.shape_functions, 1);
                    obj.CouplingInterface2.generateSpacesAndMeshes([nQuad, nQuad]);
                    obj.CouplingInterface2.generateCouplingMatrices();
                    obj.QuadPointsSide2 = QuadPoints2;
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

