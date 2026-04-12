% MNA_InductorMutual_FC: creates a MNA_Element representing a mutual
% inductor -- flux charge implementation
%
%   Inductor = MNA_InductorMutual_FC(inductanceMatrix);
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
%   L:   inductance matrix (Henry)
%
% OUTPUT:
%
%   obj:    MNA_InductorMutual_FC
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
classdef MNA_InductorMutual_FC < MNA_Element
    properties
        L;              % [H] inductance matrix
        NumberPortsIn;    % number of input ports
        phiDOFs;        % DOFs for external voltage potentials
        PhiDOFs;        % DOFs for magnetic fluxes
        iDOFs;          % DOFs for currents
    end
    methods
        function obj = MNA_InductorMutual_FC(L)
            obj.NumberPortsIn = size(L, 1);
            obj.NumberDOF = 2*size(L, 1);
            obj.phiDOFs = 1:obj.NumberDOF;
            obj.PhiDOFs = obj.phiDOFs(end) + (1:obj.NumberPortsIn);
            obj.iDOFs = obj.PhiDOFs(end) + (1:obj.NumberPortsIn);
            obj.L = L;
            obj.A = sparse([1:2:obj.NumberDOF, 2:2:obj.NumberDOF], [1:obj.NumberPortsIn, 1:obj.NumberPortsIn], ...
                    [ones(1, obj.NumberPortsIn), -ones(1, obj.NumberPortsIn)], obj.NumberDOF, obj.NumberPortsIn);
        end

        %%%%%%%% element equations
        % AL*iL = 0
        % -d/dt Phi + AL'*phi = 0
        % Phi - Li = 0;
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(2*obj.NumberDOF, 2*obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(2*obj.NumberDOF, 2*obj.NumberDOF);
                Mlin(obj.PhiDOFs, obj.PhiDOFs) = -eye(obj.NumberPortsIn);
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(2*obj.NumberDOF, 2*obj.NumberDOF);
            if nargout == 2
                Klin = sparse(2*obj.NumberDOF, 2*obj.NumberDOF);
                Klin(obj.iDOFs, obj.iDOFs) = -obj.L;
                Klin(obj.iDOFs, obj.PhiDOFs) = eye(obj.NumberPortsIn);
                Klin(obj.phiDOFs, obj.iDOFs) = obj.A; 
                Klin(obj.PhiDOFs, obj.phiDOFs) = obj.A'; 
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(2*obj.NumberDOF, 1);
            Flin = sparse(2*obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(2*obj.NumberDOF, 2*obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = obj.A'*ys(obj.phiDOFs, :);
            obj.Solution.FluxLinkage = ys(obj.PhiDOFs, :);
            obj.Solution.Current = ys(obj.iDOFs, :);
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

