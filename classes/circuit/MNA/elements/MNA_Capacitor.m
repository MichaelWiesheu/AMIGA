% MNA_Capacitor: creates a MNA_Element representing a capacitor
%
%   Capacitor = MNA_Capacitor(capacitance);
%
% INPUT:
%
%   C:   capacitance (Farad)
%
% OUTPUT:
%
%   obj:    MNA_Capacitor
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


classdef MNA_Capacitor < MNA_Element
    properties
        Capacitance;    % constant (F)
    end
    
    methods
        function obj = MNA_Capacitor(C)
            obj.NumberDOF = 0;
            obj.Capacitance = C;
        end

        %%%%%%%% element equations
        % AC*C*AC'*phi_dot = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(2, 2);
            Mlin = [obj.Capacitance , -obj.Capacitance; 
                    -obj.Capacitance, obj.Capacitance];
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(2, 2);
            Klin = sparse(2, 2);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(2, 1);
            Flin = sparse(2, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(2, 2);
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = obj.A'*ys(1:2, :);
            obj.Solution.Current = obj.Capacitance* obj.A'*ysprime(1:2, :);
            obj.Solution.Energy = 0.5*obj.Capacitance.*obj.Solution.Voltage.^2;
        end

        function plotSolution(obj)
            figure()
            sgt = sgtitle(obj.Name);
            sgt.Interpreter = "none";
            subplot(3, 1, 1)
            plot(obj.Solution.Time, obj.Solution.Voltage, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            title("Voltage")
            grid on
            subplot(3, 1, 2)
            plot(obj.Solution.Time, obj.Solution.Current, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Current (A)")
            xlabel("Time (s)")
            title("Current")
            grid on
            subplot(3, 1, 3)
            plot(obj.Solution.Time, obj.Solution.Energy, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Energy (J)")
            xlabel("Time (s)")
            title("Energy")
            grid on
        end
    end
end

