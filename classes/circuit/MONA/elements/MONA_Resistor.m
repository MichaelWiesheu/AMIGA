% MONA_Resistor: creates a MONA_Element representing a resistor
%
%   Resistor = MONA_Resistor(R, args);
%
% INPUT:
%
%   R:    resistance (Ohm)
%   args: alternatively, specify CrossSection (m^2), Conductivity (S/m) and Length (m)
%
% OUTPUT:
%
%   obj:    MONA_Resistor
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

classdef MONA_Resistor < MONA_Element
    properties
        Resistance;     % constant (Ohm)
        Conductance;    % constant (Siemens)
    end
    
    methods
        function obj = MONA_Resistor(resistance, args)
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
                fprintf('MONA_Resistor: Automaticalls calculated resistance to %.4g\n', obj.Resistance);
            else
                error('MONA_Resistor: Specify either resistance or crosssection, conductivity and length');
            end
        end

        %%%%%%%% element equations
        % AR*G*AR'*Psi_dot = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(2, 2);
            if nargout == 2
                Mlin = obj.Conductance*[1, -1; -1, 1];
            end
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

        %%%%%%%% postprocessing
        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = obj.A'*ysprime;
            obj.Solution.Current = obj.Conductance*obj.Solution.Voltage;
            obj.Solution.PowerLoss = -obj.Solution.Voltage.*obj.Solution.Current;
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
            plot(obj.Solution.Time, obj.Solution.PowerLoss, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("PowerLoss (W)")
            xlabel("Time (s)")
            title("Power Loss")
            grid on
        end
    end
end

