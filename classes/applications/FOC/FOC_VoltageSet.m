% FOC_VoltageSet: forwards the real u-v-w voltages to the voltage sources
%
% INPUT:
%
%   UVWelement:          FOC element that provides u-v-w unknowns (e.g. FOC_DQ_UVW)
%   SourceU:             Source element to which the voltages are written (e.g. MNA_VoltageSource)
%   SourceV:             Source element to which the voltages are written (e.g. MNA_VoltageSource)
%   SourceW:             Source element to which the voltages are written (e.g. MNA_VoltageSource)
%
%   args.Symmetry        Symmetry of the field model in case the voltage needs to be scaled down  
%
%
% OUTPUT:
%
%   obj:    FOC_VoltageSet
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


classdef FOC_VoltageSet < EQS_Element
    properties (Access = public)
        UVWelement;
        Symmetry;
    end

    methods
        function obj = FOC_VoltageSet(UVWelement, SourceU, SourceV, SourceW, args)
            arguments
                UVWelement 
                SourceU 
                SourceV 
                SourceW 
                args.Symmetry = 2;
            end
            obj.NumberDOF = 0;
            obj.addExternalElement(UVWelement);
            obj.addExternalElement(SourceU);
            obj.addExternalElement(SourceV);
            obj.addExternalElement(SourceW);
            obj.Symmetry = args.Symmetry;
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
            Uu = y(1);
            Uv = y(2);
            Uw = y(3);
            Fnonlin(4) = -Uu/obj.Symmetry;
            Fnonlin(5) = -Uv/obj.Symmetry;
            Fnonlin(6) = -Uw/obj.Symmetry;
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            J(4,1) = -1/obj.Symmetry;
            J(5,2) = -1/obj.Symmetry;
            J(6,3) = -1/obj.Symmetry;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Vu = ys(1, :);
            obj.Solution.Vv = ys(2, :);
            obj.Solution.Vw = ys(3, :);
        end
    end
end