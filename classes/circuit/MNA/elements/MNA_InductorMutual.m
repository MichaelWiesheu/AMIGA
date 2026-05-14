% MNA_InductorMutual: creates a MNA_Element representing a mutual inductor
%
%   Inductor = MNA_InductorMutual(inductanceMatrix);
%
% When added to an equation system, the node numbering is as follows:
%
% n1 n3 n5 ...
% |  |  |
% |  |  |
% |  |  |
% n2 n4 n6 ...
%
% INPUT:
%
%   L:   inductance matrix
%
% OUTPUT:
%
%   obj:    MNA_InductorMutual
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

classdef MNA_InductorMutual < MNA_Element
    properties
        Inductance;     % [H] inductance matrix
        phiDOFs;        % DOFs for external voltage potentials
        iDOFs;          % DOFs for currents
    end
    
    methods
        function obj = MNA_InductorMutual(L)
            obj.NumberDOF = size(L, 1);
            obj.Inductance = L;
            obj.phiDOFs = 1:2*obj.NumberDOF;
            obj.iDOFs = obj.phiDOFs(end) + (1:obj.NumberDOF);
            obj.A = sparse([1:2:2*obj.NumberDOF, 2:2:2*obj.NumberDOF], [1:obj.NumberDOF, 1:obj.NumberDOF], ...
                    [ones(1, obj.NumberDOF), -ones(1, obj.NumberDOF)], 2*obj.NumberDOF, obj.NumberDOF);
        end

        %%%%%%%% element equations
        % AL*iL = 0
        % -L d/dti + AL'*phi = 0;
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(3*obj.NumberDOF, 3*obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(3*obj.NumberDOF, 3*obj.NumberDOF);
                Mlin(obj.iDOFs, obj.iDOFs) = -obj.Inductance;
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(3*obj.NumberDOF, 3*obj.NumberDOF);
            if nargout == 2
                Klin = sparse(3*obj.NumberDOF, 3*obj.NumberDOF);
                Klin(obj.phiDOFs, obj.iDOFs) = obj.A; 
                Klin(obj.iDOFs, obj.phiDOFs) = obj.A'; 
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(3*obj.NumberDOF, 1);
            Flin = sparse(3*obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(3*obj.NumberDOF, 3*obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = obj.A'*ys(obj.phiDOFs, :);
            obj.Solution.Current = ys(obj.iDOFs, :);
            obj.Solution.FluxLinkage = obj.Inductance*obj.Solution.Current;
        end

        function plotSolution(obj)
            figure()
            sgt = sgtitle(obj.Name);
            sgt.Interpreter = "none";
            subplot(3, 1, 1)
            plot(obj.Solution.Time, obj.Solution.Voltage, LineWidth=1.5)
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            title("Voltage")
            grid on
            subplot(3, 1, 2)
            plot(obj.Solution.Time, obj.Solution.Current, LineWidth=1.5);
            ylabel("Current (A)")
            xlabel("Time (s)")
            title("Current")
            grid on
            subplot(3, 1, 3)
            plot(obj.Solution.Time, obj.Solution.FluxLinkage, LineWidth=1.5);
            ylabel("Flux Linkage (Wb)")
            xlabel("Time (s)")
            title("Flux Linkage")
            grid on
        end
    end
end

