% MONA_VoltageSource: creates a MONA_Element representing a voltage source
%
%   VoltageSource = MONA_VoltageSource(voltage);
%
% INPUT:
%
%   voltage:   constant or time dependent function (V)
%
% OUTPUT:
%
%   obj:    MONA_VoltageSource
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

classdef MONA_VoltageSource < MONA_Element
    properties
        Voltage;    % constant or time dependent function (V)
    end
    
    methods
        function obj = MONA_VoltageSource(v)
            obj.NumberDOF = 1;
            if isnumeric(v)
                obj.Voltage = @(t) ones(size(t))*v;
            elseif isa(v, 'function_handle')
                obj.Voltage = v;
            else
                error('MONA_VoltageSource: The voltage must be a scalar or function dependent on time!')
            end
        end

        %%%%%%%% element equations
        % AV*q_dot = 0
        % AV'*q_dot - us = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(3, 3);
            if nargout == 2
                Mlin = [0, 0,  1;
                        0, 0, -1;
                        1, -1, 0];
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(3, 3);
            Klin = sparse(3, 3);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = [0; 0; -obj.Voltage(t)];
            if nargout == 2
                Flin = sparse(3, 1);
            end
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(3, 3);
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = obj.A'*ysprime(1:2, :);
            obj.Solution.Current = ysprime(3, :);
            obj.Solution.Power = -obj.Solution.Voltage.*obj.Solution.Current;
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
            plot(obj.Solution.Time, obj.Solution.Power, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Power (W)")
            xlabel("Time (s)")
            title("Power")
            grid on
        end
    end
end

