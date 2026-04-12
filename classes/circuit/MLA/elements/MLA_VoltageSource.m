% MLA_VoltageSource: creates a MLA_Element representing a voltage source
%
%   VoltageSource = MLA_VoltageSource(voltage);
%
% INPUT:
%
%   voltage:   constant or time dependent function (V)
%
% OUTPUT:
%
%   obj:    MLA_VoltageSource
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

classdef MLA_VoltageSource < MLA_Element
    properties
        Voltage;    % [V] constant or time dependent function
    end
    
    methods
        function obj = MLA_VoltageSource(v)
            obj.NumberDOF = 0;
            if isnumeric(v)
                obj.Voltage = @(t) ones(size(t))*v;
            elseif isa(v, 'function_handle')
                obj.Voltage = v;
            else
                error('MLA_VoltageSource: The voltage must be a scalar or function dependent on time!')
            end
        end

        %%%%%%%% element equations
        % 0 = B'*u - us;
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
            Mlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
            Klin = sparse(obj.NumberDOFext, obj.NumberDOFext);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = obj.B*obj.Voltage(t);
            Flin = sparse(obj.NumberDOFext, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext, obj.NumberDOFext);
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Current = obj.B*ys;
            obj.Solution.Voltage = obj.Voltage(ts);
            obj.Solution.Power = -obj.Solution.Voltage.*obj.Solution.Current;
        end

        function plotSolution(obj)
            figure()
            sgt = sgtitle(obj.Name);
            sgt.Interpreter = "none";
            subplot(2,1,1)
            plot(obj.Solution.Time, obj.Solution.Voltage, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            title("Voltage")
            grid on
            subplot(2,1,2)
            plot(obj.Solution.Time, obj.Solution.Current, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Current (A)")
            xlabel("Time (s)")
            title("Current")
            grid on
        end
    end
end

