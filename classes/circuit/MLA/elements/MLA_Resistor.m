% MLA_Resistor: creates a MLA_Element representing a resistor
%
%   Resistor = MLA_Resistor(R, args);
%
% INPUT:
%
%   R:    resistance
%   alternatively, specify 
%   args:   CrossSection [m^2]
%   args:   Conductivity [S/m]
%   args:   Length [m]
%
% OUTPUT:
%
%   obj:    MLA_Resistor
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

classdef MLA_Resistor < MLA_Element
    properties
        Resistance;     % [Ohm] constant
        Conductance;    % [S] constant
    end
    
    methods
        function obj = MLA_Resistor(resistance, args)
            arguments
                resistance = [];
                args.CrossSection = [];
                args.Conductivity = [];
                args.Length = [];
            end
            obj.NumberDOF = 0;
            obj.calculateResistance(resistance, args.CrossSection, args.Conductivity, args.Length);
            obj.Conductance = 1/obj.Resistance;
        end

        function calculateResistance(obj, resistance, crosssection, conductivity, length)
            if ~isempty(resistance)
                obj.Resistance = resistance;
            elseif ~isempty(crosssection) && ~isempty(conductivity) && ~isempty(length)
                obj.Resistance = length/(crosssection*conductivity);
                fprintf('MLA_Resistor: Automaticalls calculated resistance to %.4g\n', obj.Resistance);
            else
                error('MLA_Resistor: Specify either resistance or crosssection, conductivity and length');
            end
        end

        %%%%%%%% element equations
        % B*R*B'*iLoop = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
            Mlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext, obj.NumberDOFext);
            if nargout == 2
                Klin = obj.B*obj.Resistance*obj.B';
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOFext, 1);
            Flin = sparse(obj.NumberDOFext, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext, obj.NumberDOFext);
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Current = obj.B'*ys;
            obj.Solution.Voltage = obj.Resistance*obj.Solution.Current;
            obj.Solution.PowerLoss = -obj.Solution.Voltage.*obj.Solution.Current;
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

