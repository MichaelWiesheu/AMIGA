% FOC_SpeedSet: forwards the real speed to the speed controller
%
% INPUT:
%
%   SpeedControl           FOC_SpeedControl
%   Rotation               rotational element that provides the angle (e.g. ROT_HarmonicMortaring)
%
% OUTPUT:
%
%   obj:    FOC_SpeedSet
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


classdef FOC_SpeedSet < EQS_Element
    properties (Access = public)
        OmegaDOF;
        SpeedControl;
        Rotation;
    end

    methods
        function obj = FOC_SpeedSet(SpeedControl, Rotation)
            obj.NumberDOF = 0;
            obj.addExternalElement(SpeedControl, 1);
            obj.addExternalElement(Rotation);
            obj.SpeedControl = SpeedControl;
            obj.Rotation = Rotation;
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin(1, end) = 1;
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
            obj.SpeedControl.Solution.Omega = ys(end, :);
            obj.SpeedControl.Solution.Torque = obj.Rotation.Solution.Torque;
        end
    end
end