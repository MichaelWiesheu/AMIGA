% MONA_Inductor: creates a MONA_Element representing an inductor
%
%   Inductor = MONA_Inductor(inductance);
%
% INPUT:
%
%   L:   inductance (Henry)
%
% OUTPUT:
%
%   obj:    MONA_Inductor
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

classdef MONA_Inductor < MONA_Element
    properties
        Inductance;     % constant (H)
    end
    
    methods
        function obj = MONA_Inductor(L)
            obj.NumberDOF = 0;
            obj.Inductance = L;
        end

        %%%%%%%% element equations
        % AL*L^-1*AL'*Psi = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(2, 2);
            Mlin = sparse(2, 2);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(2, 2);
            Klin = obj.Inductance^-1* [1, -1; -1, 1];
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
            obj.Solution.Voltage = obj.A'*ysprime;
            obj.Solution.Current = obj.Inductance^-1 *obj.A'*ys;
            obj.Solution.Power = obj.Solution.Voltage.*obj.Solution.Current;
            obj.Solution.Energy = 0.5*obj.Inductance.*obj.Solution.Current.^2;
            obj.Solution.Flux = obj.A'*ys;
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

