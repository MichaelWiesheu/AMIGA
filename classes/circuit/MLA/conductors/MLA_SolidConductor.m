% MLA_SolidConductor: field-circuit coupling via the solid conductor model
%
%   SolidConductor = MLA_SolidConductor(material, phaseDefinition, circuit, voltageProxy, args);
%
% INPUT:
%
%   material:               magnetic material that represents the coil
%   phaseDefinition         struct with "Regions" (containing the region numbers) and "Direction" (1/-1 for in/out)
%                           region numbers within a struct entry are connected in parallel, each struct entry is connected in
%                           series
%   circuit                 connected circuit
%   voltageProxy            MLA_VoltageSource with no set voltage that provides the correct loop matrix
% 
%   args.PlotColor          plot color if plotted in the geometry
%
% OUTPUT:
%
%   obj:    MLA_SolidConductor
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

classdef MLA_SolidConductor < MLA_Element & CircuitInterface
    properties
        Circuit;            % connected MLA circuit
        aDOFs;              % magnetic field indices
        iLoopDOFs;          % MLA loop indices
        uDOF;               % internal voltage DOF
        Conductance;        % [S] lumped conductance
        Resistance;         % [Ohm] lumped conductance
        Q;                  % coupling vector
        Msigma;             % conductivity matrix
    end

    methods
        function obj = MLA_SolidConductor(material, phaseDefinition, circuit, voltageProxy, args)
            arguments
                material MAT_Magnetic
                phaseDefinition 
                circuit MLA
                voltageProxy 
                args.PlotColor = [0, 0, 0];
            end
            obj@CircuitInterface(material, phaseDefinition, "PlotColor", args.PlotColor);
            material.addCurrentPostprocessing(obj, horzcat(phaseDefinition.Regions));

            if obj.Conductivity == 0
                warning("The conductivity of the solid conductor material must be > 0!");
            end
            obj.NumberDOF = 1;
            
            obj.addExternalElement(material.Region, material.Space.gnum);
            obj.Circuit = circuit;
            obj.Q = obj.getQ();
            obj.Msigma = obj.getMsigma();
            
            LoopIndices = circuit.getElementIndices(voltageProxy);
            obj.B = voltageProxy.B;

            obj.addExternalElement(circuit, LoopIndices); % circuit.Loops

            obj.aDOFs = 1:material.Space.ndof;
            obj.iLoopDOFs = material.Space.ndof + (1:numel(LoopIndices));
            obj.uDOF = material.Space.ndof + numel(LoopIndices) + 1;
            obj.Conductance = sum(vertcat(obj.Phases.Conductance));
            obj.Resistance = 1/obj.Conductance;
        end

        % Field:      (M_sigma*a_dot) + (K_nu*a) - Q'*u_sol = 0
        % Circuit:      (M_crc*iLoop_dot) + (K_crc*iLoop) + B*u_sol = 0  
        % Coupling:                Q.T*a_dot - G*u_sol + B'*iLoop = 0
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Mlin(obj.uDOF, obj.aDOFs) = obj.Q';
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Klin(obj.aDOFs, obj.uDOF) = -obj.Q;
                Klin(obj.iLoopDOFs, obj.uDOF)  = obj.B;
                Klin(obj.uDOF, obj.iLoopDOFs)  = obj.B';
                Klin(obj.uDOF, obj.uDOF)       = -obj.Conductance;
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
            Flin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Voltage = ys(obj.uDOF, :);
            obj.Solution.Current = obj.B'*ys(obj.iLoopDOFs, :);
            obj.Solution.PowerLoss = zeros(1, numel(ts));
            obj.Solution.AzPrime = ysprime(obj.aDOFs, :);
            for iTime = 1:numel(ts)
                usol = obj.Solution.Voltage(iTime);
                adot = ysprime(obj.aDOFs, iTime);
                obj.Solution.PowerLoss(iTime) = -adot'*obj.Msigma*adot + 2*usol*obj.Q'*adot - usol*obj.Conductance*usol;
            end
        end

        function J = getCurrentDensity(obj, t, x, ~, AzPrime, reg)
            if isscalar(obj.Solution.Time)
                deltaPhi = -obj.Solution.Voltage / obj.ParentRegion.Length;
            else
                deltaPhi = -interp1(obj.Solution.Time, obj.Solution.Voltage, t) / obj.ParentRegion.Length;
            end
            % find correct phase
            for iPhase = 1:numel(obj.Phases)
                if ismember(reg, obj.Phases(iPhase).Regions)
                    direction = obj.Phases(iPhase).Direction;
                    J = direction*obj.Conductivity*(-AzPrime - deltaPhi);
                    break;
                end
            end
        end

        function Pv = getLossDensity(obj, t, x, ~, AzPrime, reg)
            if isscalar(obj.Solution.Time)
                deltaPhi = -obj.Solution.Voltage / obj.ParentRegion.Length;
            else
                deltaPhi = -interp1(obj.Solution.Time, obj.Solution.Voltage, t) / obj.ParentRegion.Length;
            end
            % find correct phase
            for iPhase = 1:numel(obj.Phases)
                if ismember(reg, obj.Phases(iPhase).Regions)
                    direction = obj.Phases(iPhase).Direction;
                    Pv = direction*obj.Conductivity*(-AzPrime - deltaPhi).^2;
                    break;
                end
            end
        end

        function plotSolution(obj)
            figure()
            sgtitle(obj.Name)
            subplot(3,1,1)
            plot(obj.Solution.Time, obj.Solution.Voltage, "Color", TUDa_getColor("1b"), LineWidth=1.5)
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            title("Voltage")
            grid on
            subplot(3,1,2)
            plot(obj.Solution.Time, obj.Solution.Current, "Color", TUDa_getColor("1b"), LineWidth=1.5)
            ylabel("Current (A)")
            xlabel("Time (s)")
            title("Current")
            grid on
            subplot(3,1,3)
            plot(obj.Solution.Time, obj.Solution.PowerLoss, "Color", TUDa_getColor("1b"), LineWidth=1.5)
            ylabel("Power (W)")
            xlabel("Time (s)")
            title("Power Loss")
            grid on
        end
    end
end


