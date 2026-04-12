% MONA_CurrentSource: creates a MONA_Element representing a current source
%
%   CurrentSource = MONA_CurrentSource(current);
%
% INPUT:
%
%   current:   constant or time dependent function (A)
%
% OUTPUT:
%
%   obj:    MONA_CurrentSource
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

classdef MONA_CurrentSource < MONA_Element
    properties
        Current;    % [A] constant or time dependent function 
    end

    methods
        function obj = MONA_CurrentSource(is)
            obj.NumberDOF = 0;
            if isnumeric(is)
                obj.Current = @(t) is*ones(size(t));
            elseif isa(is, 'function_handle')
                obj.Current = is;
            else
                error('MONA_CurrentSource: The current must be a scalar or function dependent on time!')
            end
        end

        %%%%%%%% element equations
        % AI*iI = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(2, 2);
            Mlin = sparse(2, 2);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(2, 2);
            Klin = sparse(2, 2);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = obj.A*obj.Current(t);
            Flin = sparse(2, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(2, 2);
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = obj.A'*ysprime(1:2, :);
            obj.Solution.Current = obj.Current(ts);
            obj.Solution.Power = -obj.Solution.Voltage.*obj.Solution.Current;
        end

        function plotSolution(obj)
            figure()
            sgt = sgtitle(obj.Name);
            sgt.Interpreter = "none";
            subplot(2, 1, 1)
            plot(obj.Solution.Time, obj.Solution.Voltage, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            title("Voltage")
            grid on
            subplot(2, 1, 2)
            plot(obj.Solution.Time, obj.Solution.Current, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Current (A)")
            xlabel("Time (s)")
            title("Current")
            grid on
            subplot(3, 1, 3)
            plot(obj.Solution.Time, obj.Solution.Power, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Power (W)")
            xlabel("Time (s)")
            title("Power")
            grid on
        end
    end
end

