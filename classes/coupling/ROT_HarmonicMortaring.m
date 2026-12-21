% ROT_HarmonicMortaring: extension of the CPL_HarmonicMortaring class including the rotational dofs for position and speed
%
% INPUT:
%
%   region1           rotating region (e.g. IGA_RegionMagnetic, FEM_RegionMagnetic)
%   sides1            boundary numbers for the coupling of region1
%   region2           static region (e.g. IGA_RegionMagnetic, FEM_RegionMagnetic)
%   sides2            boundary numbers for the coupling of region2
% 
%   args.LoadFunction           time dependent function for the load torque
%   args.Inertia                rotor inertia
%   args.FrictionCoefficient    friction coefficient
%   args.Symmetry               symmetry reduction of rotor/stator for adjusting the torque for the full machine
%
% OUTPUT:
%
%   obj:    ROT_HarmonicMortaring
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


classdef ROT_HarmonicMortaring < CPL_HarmonicMortaring
    properties (Access = public)
        LoadFunction;
        Inertia;
        thetaDOF;
        omegaDOF;
        FrictionCoefficient;
        Symmetry;
    end

    methods (Access = public)
        function obj = ROT_HarmonicMortaring(region1, sides1, region2, sides2, args)
            arguments
                region1; 
                sides1;
                region2; 
                sides2;
                args.LoadFunction = @(t) zeros(size(t));
                args.Inertia = 1e-2;
                args.FrictionCoefficient = 1e-2;
                args.Symmetry = region1.Symmetry;
            end
            obj@CPL_HarmonicMortaring(region1, sides1, region2, sides2);
            obj.LoadFunction = args.LoadFunction;
            obj.Inertia = args.Inertia;
            obj.FrictionCoefficient = args.FrictionCoefficient;
            obj.Symmetry = args.Symmetry;
        end

        function setHarmonics(obj, type, args)
            arguments
                obj 
                type {mustBeMember(type, ["automatic", "manual"])};
                args.SinValues = [];
                args.CosValues = [];
                args.SymmetryType {mustBeMember(args.SymmetryType, ["periodic", "antiperiodic", "none"])} = "none";
                args.Symmetry = [];
                args.IncludeOffset (1,1) logical = false;
                args.DofRatio = 0.6;
            end
            cellargs = namedargs2cell(args);
            setHarmonics@CPL_HarmonicMortaring(obj, type, cellargs{:});
            % Angle and Velocity as additional DOFs
            obj.thetaDOF = obj.NumberDOFext+obj.NumberDOF + 1;
            obj.omegaDOF = obj.NumberDOFext+obj.NumberDOF + 2;
            obj.NumberDOF = obj.NumberDOF + 2;
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Mlin(obj.thetaDOF, obj.thetaDOF) = 1;
                Mlin(obj.omegaDOF, obj.omegaDOF) = obj.Inertia;
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            % Nonlinear because matrix can change with rotation angle
            if y(obj.thetaDOF) ~= obj.CouplingInterface1.RotationAngle
                obj.setRotationAngle(y(obj.thetaDOF));
            end
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Knonlin(obj.a1DOFs, obj.couplingDOFs) = obj.Sgn1*obj.CouplingInterface1.CouplingMatrix *obj.MaterialParameter*obj.Region1.Length;
            Knonlin(obj.couplingDOFs, obj.a1DOFs) = obj.Sgn1*obj.CouplingInterface1.CouplingMatrix'*obj.MaterialParameter*obj.Region1.Length;
                
            if nargout == 2
                Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);    
                Klin(obj.a2DOFs, obj.couplingDOFs) = obj.Sgn2*obj.CouplingInterface2.CouplingMatrix *obj.MaterialParameter*obj.Region2.Length;
                Klin(obj.couplingDOFs, obj.a2DOFs) = obj.Sgn2*obj.CouplingInterface2.CouplingMatrix'*obj.MaterialParameter*obj.Region2.Length;
                Klin(obj.thetaDOF, obj.omegaDOF) = -1;
                Klin(obj.omegaDOF, obj.omegaDOF) = obj.FrictionCoefficient;
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            if y(obj.thetaDOF) ~= obj.CouplingInterface1.RotationAngle
                obj.setRotationAngle(y(obj.thetaDOF));
            end
            Tem = y(obj.a1DOFs)'*obj.CouplingInterface1.CouplingMatrixDer*y(obj.couplingDOFs)*obj.MaterialParameter*obj.Region1.Length*obj.Symmetry;
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin(end) = - Tem + obj.LoadFunction(t);
            if nargout == 2
                Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            end
        end

        function J = JacobianMatrix(obj, t, y)
            if y(obj.thetaDOF) ~= obj.CouplingInterface1.RotationAngle
                obj.setRotationAngle(y(obj.thetaDOF));
            end
            a1 = y(obj.a1DOFs);
            lambda = y(obj.couplingDOFs);
            Grtder = obj.CouplingInterface1.CouplingMatrixDer*obj.MaterialParameter*obj.Region1.Length;
            Grtder2 = obj.CouplingInterface1.CouplingMatrixDer2*obj.MaterialParameter*obj.Region1.Length;

            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            J(obj.a1DOFs, obj.thetaDOF) =        obj.Sgn1*Grtder*lambda;
            J(obj.couplingDOFs, obj.thetaDOF) =  obj.Sgn1*Grtder'*a1;
            J(obj.omegaDOF, obj.a1DOFs) =        -(Grtder*lambda)'*obj.Symmetry;
            J(obj.omegaDOF, obj.couplingDOFs) =  -a1'*Grtder*obj.Symmetry;
            J(obj.omegaDOF, obj.thetaDOF) =      -a1'*Grtder2*lambda*obj.Symmetry;
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            a1 = ys(obj.a1DOFs, :);
            a2 = ys(obj.a2DOFs, :);
            obj.Solution.Values = ys(obj.couplingDOFs, :);
            obj.Solution.Theta = ys(obj.thetaDOF, :);
            obj.Region1.Solution.RotationAngle = obj.Solution.Theta;
            obj.Solution.Omega = ys(obj.omegaDOF, :);
            obj.Solution.Torque = zeros(size(ts));
            obj.Solution.Energy = 0.5*obj.Inertia.*obj.Solution.Omega.^2;
            obj.Solution.PowerLoss = -obj.FrictionCoefficient.*obj.Solution.Omega.^2;
            % TBD POWER Input -> external load

            for iVal = 1:size(ys, 2)
                a1i = a1(:, iVal);
                a2i = a2(:, iVal);
                lambdai = obj.Solution.Values(:, iVal);
                obj.setRotationAngle(obj.Solution.Theta(iVal));
                obj.Solution.Torque(iVal) = obj.MaterialParameter*a1i'*obj.CouplingInterface1.CouplingMatrixDer*lambdai*obj.Region1.Length*obj.Symmetry;
            end
        end

        function plotSolution(obj)
            figure("Name", "Rotation")
            subplot(2,1,1);
            
            hold on
            plot(obj.Solution.Time, obj.Solution.Torque, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            xlabel("Time (s)");
            ylabel("Torque (Nm)");
            grid on
            
            subplot(2,1,2);
            hold on
            plot(obj.Solution.Time, obj.Solution.Omega, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            xlabel("Time (s)");
            ylabel("Angular Frequency (rad/s)");
            grid on
        end
    end
end