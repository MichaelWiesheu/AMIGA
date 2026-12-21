% FOC_CurrentSet: forwards the real dq-currents from an analytic model or the uvw-dq transform to the
%                 current controller model
%
% INPUT:
%
%   DQelement:           FOC element that has id and iq as first and second variables
%   CurrentController:   FOC_CurrentController
%
% OUTPUT:
%
%   obj:    FOC_CurrentSet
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


classdef FOC_CurrentSet < EQS_Element
    properties (Access = public)
        CurrentPI;
    end

    methods
        function obj = FOC_CurrentSet(DQelement, CurrentController)
            obj.NumberDOF = 0;
            obj.addExternalElement(DQelement, 1:2); % id, iq
            obj.addExternalElement(CurrentController, 1:2); % id_ref, iq_ref
            obj.CurrentPI = CurrentController;
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Id = y(1);
            Iq = y(2);
            Fnonlin(3) = Id;
            Fnonlin(4) = Iq;
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            J(3,1) = 1;
            J(4,2) = 1;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Id = ys(1, :);
            obj.Solution.Iq = ys(2, :);
            obj.CurrentPI.Solution.Id = ys(1, :);
            obj.CurrentPI.Solution.Iq = ys(2, :);
        end
    end
end