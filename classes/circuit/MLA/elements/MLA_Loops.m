% MLA_LOOPS: loops for a MLA simulation. They have no contributions, but
% serve as external DOFs for connected elements. Automatically generated in
% a MLA system.
%
%   Loops = MLA_Loops();
%
% OUTPUT:
%
%   obj:    MLA_Loops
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

classdef MLA_Loops < MLA_Element

    methods
        function obj = MLA_Loops()
            obj.NumberDOFext = 0;
            obj.NumberDOF = 0;
        end

        %%%%%%%% element equations: Loops have no contribution
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            Mlin = sparse(obj.NumberDOF, obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            Klin = sparse(obj.NumberDOF, obj.NumberDOF);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOF, 1);
            Flin = sparse(obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOF, obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.LoopCurrents = ys;
        end
        
        function plotSolution(obj)
            figure();
            sgt = sgtitle(obj.Name);
            sgt.Interpreter = "none";
            plot(obj.Solution.Time, obj.Solution.LoopCurrents)
            title("Loop Currents")
            ylabel("Current (A)")
            xlabel("Time (s)");
            legend("Loop "+string(obj.LoopNumbers));
            grid on
        end
    end
end

