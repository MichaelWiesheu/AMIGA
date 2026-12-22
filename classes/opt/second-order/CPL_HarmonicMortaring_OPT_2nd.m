% CPL_HarmonicMortaring_OPT_2nd: extension of CPL_HarmonicMortaring_OPT for second order optimization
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


classdef CPL_HarmonicMortaring_OPT_2nd < CPL_HarmonicMortaring_OPT & OPT_Element_2nd

    methods
        function Lyy = function_Lyy(obj, t, x, y, z)
            Lyy = sptensor([],[],[obj.NumberDOF, obj.NumberDOF, obj.NumberOptimizationResponses]);
            
            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(indTorque)
                LyyTorque = zeros(obj.NumberDOF, obj.NumberDOF);
                LyyTorque(obj.a1DOFs, obj.couplingDOFs) = obj.MaterialParameter*obj.CouplingInterface1.CouplingMatrixDer *obj.Region1.Length*obj.Region1.Symmetry;
                LyyTorque(obj.couplingDOFs, obj.a1DOFs) = obj.MaterialParameter*obj.CouplingInterface1.CouplingMatrixDer'*obj.Region1.Length*obj.Region1.Symmetry;
                Lyy(:,:, indTorque) = sptensor(LyyTorque);
            end
        end

        function Lxy = function_Lxy(obj, t, x, y, z)
            Lxy = [];
        end

        function Lxx = function_Lxx(obj, t, x, y, z)
            Lxx = [];
        end
    end
end

