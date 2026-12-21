% FOC_CurrentExtract: equation element that extracts the three-phase currents from the individual
%                     stranded conductors and provides them as own variables in this object
%
% INPUT:
%
%   PhaseU:           stranded conductor model
%   PhaseV:           stranded conductor model
%   PhaseW:           stranded conductor model
%
% OUTPUT:
%
%   obj:    FOC_CurrentExtract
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


classdef FOC_CurrentExtract < EQS_Element
    properties (Access = public)

    end

    methods
        function obj = FOC_CurrentExtract(PhaseU, PhaseV, PhaseW)
            obj.NumberDOF = 3;
            obj.addExternalElement(PhaseU);
            obj.addExternalElement(PhaseV);
            obj.addExternalElement(PhaseW);
        end

        %%%%%%%% element equations
        % iu = y(1)
        % iv = y(2)
        % iw = y(3)
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin(4,1) = 1;
            Klin(4,4) = -1;
            Klin(5,2) = 1;
            Klin(5,5) = -1;
            Klin(6,3) = 1;
            Klin(6,6) = -1;
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Iu = ys(1, :);
            obj.Solution.Iv = ys(2, :);
            obj.Solution.Iw = ys(3, :);
        end
    end
end