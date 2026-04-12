% MONA_Diode: creates a MONA_Element representing a diode
%
%   Diode = MONA_Diode(args);
%
% INPUT:
%
%   args:   Is: saturation current
%   args:   Vth: thermal voltage
%   args:   Rpar: parallel resistance
%
% OUTPUT:
%
%   obj:    MONA_Diode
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

classdef MONA_Diode < MONA_Element
    properties
        Is;     % [A] saturation current
        Vth;    % [V] thermal voltage
        Rpar;   % [Ohm] parallel resistance
    end

    methods
        function obj = MONA_Diode(args)
            arguments
                args.Is =  1e-14;
                args.Vth = 2.5e-2;
                args.Rpar = 1e12;
            end
            obj.NumberDOF = 1;
            obj.Is = args.Is;
            obj.Vth = args.Vth;
            obj.Rpar = args.Rpar;
        end

        %%%%%%%% element equations
        % AD*iD = 0
        % AD'Psi_dot - uD = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(3, 3);
            Mlin = sparse(3, 3);
            Mlin(3, 1) = 1;
            Mlin(3, 2) = -1;
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(3, 3);
            Klin = sparse(3, 3);
            Klin(3, 3) = -1;
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            v = y(3);
            I = obj.Is*(exp(v/obj.Vth) -1) + v/obj.Rpar;
            Fnonlin = [I ; -I; 0] ;
            Flin = sparse(3, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            v = y(3);
            geq = (obj.Is*exp((v)/obj.Vth))/obj.Vth + 1/obj.Rpar;
            J = sparse(3, 3);
            J(1, 3) = geq;
            J(2, 3) = -geq;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            uD = obj.A'*ysprime(1:2, :);
            % uD = ys(3, :);
            obj.Solution.Voltage = uD;
            obj.Solution.Current = obj.Is*(exp(uD/obj.Vth) -1) + uD/obj.Rpar;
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

