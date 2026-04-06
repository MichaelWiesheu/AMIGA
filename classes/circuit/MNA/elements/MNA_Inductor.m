% MNA_Inductor: creates a MNA_Element representing an inductor
%
%   Inductor = MNA_Inductor(inductance);
%
% INPUT:
%
%   L:   inductance (Henry)
%
% OUTPUT:
%
%   obj:    MNA_Inductor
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

classdef MNA_Inductor < MNA_Element
    properties
        Inductance;     % constant (H)
    end
    
    methods
        function obj = MNA_Inductor(L)
            obj.NumberDOF = 1;
            obj.Inductance = L;
        end

        %%%%%%%% element equations
        % AL*iL = 0
        % -L iL_dot + AL'*phi = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(3, 3);
            Mlin = [0, 0, 0; 
	                0, 0, 0; 
	                0, 0, -obj.Inductance];
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(3, 3);
            Klin = [0, 0,  1; 
                    0, 0, -1; 
                    1, -1, 0];
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(3, 1);
            Flin = sparse(3, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(3, 3);
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = obj.A'*ys(1:2, :);
            obj.Solution.Current = ys(3, :);
            obj.Solution.Power = obj.Solution.Voltage.*obj.Solution.Current;
            obj.Solution.Energy = 0.5*obj.Inductance.*obj.Solution.Current.^2;
            obj.Solution.Flux = obj.Inductance*obj.Solution.Current;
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
            plot(obj.Solution.Time, obj.Solution.Flux, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Flux (Wb)")
            xlabel("Time (s)")
            title("Flux")
            grid on
        end
    end
end

