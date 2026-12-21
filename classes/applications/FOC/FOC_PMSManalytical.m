% FOC_PMSManalytical: analytical PMSM model where dq currents and position/speed are computed given dq voltages
%
% INPUT:
%
%   currentController           FOC_CurrentControl that provides the voltages
%
%   args.Ld                     direct inductance
%   args.Lq                     quadrature inductance
%   args.FluxPM                 magnet flux-linkage
%   args.Rs                     stator resistance
%   args.PolePairs              pole pairs
%   args.Inertia                inertia
%   args.FirctionCoefficient    friction coefficient (beta)
%
% 
% OUTPUT:
%
%   obj:    FOC_PMSManalytical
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


classdef FOC_PMSManalytical < EQS_Element
    properties
        Ld;                     % Direct Axis Inductance
        Lq;                     % Quadrature Axis Inductance
        PsiPM;                  % Flux of Permanent Magnet
        Rs;                     % Stator Resistance
        PP;                     % Number of Poles Pairs
        Inertia;                % Motor Inertia
        FrictionCoefficient;    % Friction Coefficient
        Tload = @(t) 0;         % Load Torque
        CurrentController
    end

    methods
        function obj = FOC_PMSManalytical(currentController, args)
            arguments
                currentController FOC_CurrentControl;
                args.Ld = 0.2055;
                args.Lq = 0.332;
                args.FluxPM = 0.1144;
                args.Rs = 2.33;
                args.PolePairs = 2;
                args.Inertia = 0.00011348;
                args.FirctionCoefficient = 0.0001;
            end
            obj.Ld = args.Ld;
            obj.Lq = args.Lq;
            obj.PsiPM = args.FluxPM;
            obj.Rs = args.Rs;
            obj.PP = args.PolePairs;
            obj.FrictionCoefficient = args.FirctionCoefficient;
            obj.Inertia = args.Inertia;
            obj.CurrentController = currentController;

            obj.addExternalElement(currentController, [3,4]); % ud, uq
            obj.NumberDOF = 4; % id, iq, theta, omega
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(6, 6);
            Mlin = sparse(6, 6);
            Mlin(3,3) = obj.Ld;
            Mlin(4,4) = obj.Lq;
            Mlin(5,5) = 1;
            Mlin(6,6) = obj.Inertia;
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(6, 6);
            if nargout == 2
                Klin = sparse(6, 6);
                Klin(3,1) = -1;
                Klin(3,3) = obj.Rs;
                Klin(4,2) = -1;
                Klin(4,4) = obj.Rs;
                Klin(4,6) = obj.PP*obj.PsiPM;
                Klin(5,6) = -1;
                Klin(6,6) = obj.FrictionCoefficient;
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            ud = y(1);
            uq = y(2);
            id = y(3);
            iq = y(4);
            theta = y(5);
            omega = y(6);

            Te = 1.5*obj.PP*(obj.PsiPM*iq + (obj.Ld - obj.Lq)*id*iq);

            Fnonlin = zeros(6, 1);
            Fnonlin(3) = -obj.PP*omega*obj.Lq*iq;
            Fnonlin(4) = obj.PP*omega*obj.Ld*id;
            Fnonlin(6) = -Te + obj.Tload(t);

            Flin = zeros(6, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            id = y(3);
            iq = y(4);
            omega = y(6);

            J = sparse(6, 6);
            J(3,4) = -obj.PP*omega*obj.Lq;
            J(3,6) = -obj.PP*obj.Lq*iq;
            J(4,3) = obj.PP*omega*obj.Ld;
            J(4,6) = obj.PP*obj.Ld*id;
            J(6,3) = -1.5*obj.PP*(obj.Ld - obj.Lq)*iq;
            J(6,4) = -1.5*obj.PP*(obj.PsiPM + (obj.Ld - obj.Lq)*id);
        end

        %%%%%%%% postprocessing
        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Id = ys(3,:);
            obj.Solution.Iq = ys(4,:);
            obj.Solution.Theta = ys(5, :);
            obj.Solution.Omega = ys(6, :);
            id = obj.Solution.Id;
            iq = obj.Solution.Iq;
            obj.Solution.Torque = 1.5*obj.PP*(obj.PsiPM*iq + (obj.Ld - obj.Lq)*id.*iq);

            obj.CurrentController.Solution.Id = ys(3,:);
            obj.CurrentController.Solution.Iq = ys(4,:);
        end

        function plotSolution(obj)
            figure()
            subplot(1,2,1)
            hold on
            plot(obj.Solution.Time, obj.Solution.Id, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            plot(obj.Solution.Time, obj.Solution.Iq, "Color", TUDa_getColor("3b"), LineWidth=1.5);
            ylabel("Current (A)")
            xlabel("Time (s)")
            legend(["Id", "Iq"]);

            subplot(1,2,2)
            hold on
            plot(obj.Solution.Time, obj.Solution.Omega, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Speed (rad/s)")
            xlabel("Time (s)")
        end
    end
end

