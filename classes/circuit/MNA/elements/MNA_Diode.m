% MNA_Diode: creates a MNA_Element representing a diode
%
%   Diode = MNA_Diode(args);
%
% INPUT:
%
%   args:   Is: saturation current
%   args:   Vth: thermal voltage
%   args:   Rpar: parallel resistance
%
% OUTPUT:
%
%   obj:    MNA_Diode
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

classdef MNA_Diode < MNA_Element
    properties
        Is;     % saturation current (A)
        Vth;    % thermal voltage (V)
        Rpar;   % parallel resistance (Ohm)
    end

    methods
        function obj = MNA_Diode(args)
            arguments
                args.Is =  1e-14;
                args.Vth = 2.5e-2;
                args.Rpar = 1e12;
            end
            obj.NumberDOF = 0;
            obj.Is = args.Is;
            obj.Vth = args.Vth;
            obj.Rpar = args.Rpar;
        end

        %%%%%%%% element equations
        % AD*iD = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(2, 2);
            Mlin = sparse(2, 2);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(2, 2);
            Klin = sparse(2, 2);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            vp = y(1);
            vm = y(2);
            I = obj.Is*(exp((vp - vm)/obj.Vth) -1) + (vp - vm)/obj.Rpar;
            Fnonlin = [I; -I] ;
            Flin = sparse(2, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            vp = y(1);
            vm = y(2);
            geq = (obj.Is*exp((vp - vm)/obj.Vth))/obj.Vth + 1/obj.Rpar;
            J = [geq, -geq; -geq, geq];
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            v = [1, -1]*ys(1:2, :);
            obj.Solution.Voltage = v;
            obj.Solution.Current = obj.Is*(exp((v)/obj.Vth) -1) + (v)/obj.Rpar;
            obj.Solution.PowerLoss = -obj.Solution.Voltage.*obj.Solution.Current;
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
        end
    end
end

