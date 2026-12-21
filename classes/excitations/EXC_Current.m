% EXC_Current: current excitation by a prescribed current
%
% INPUT:
%
%   material                    MAT_Magnetic
%   phaseDefinition             struct with "Regions" (containing the region numbers) and "Direction" (1/-1 for in/out)
%                               region numbers within a struct entry are connected in parallel, each struct entry is connected in
%                               series
%   currentFunction             function in time that describes the current
%
%   args.NumberWindings         number of windings that hold the current
%   args.PlotColor              plot color of the circuit interface
%
%
% OUTPUT:
%
%   obj:    EXC_Current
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


classdef EXC_Current < EXC
    properties (Access = public)
        CircuitInterface;
    end

    methods
        function obj = EXC_Current(material, phaseDefinition, currentFunction, args)
            arguments
                material MAT
                phaseDefinition 
                currentFunction 
                args.NumberWindings = 1;
                args.PlotColor = [0,0,0];
            end
            obj@EXC(material, horzcat(phaseDefinition.Regions));
            material.addCurrentPostprocessing(obj, obj.RegionNumbers);

            obj.ExcitationFunction = currentFunction;
            obj.CircuitInterface = CircuitInterface(material, phaseDefinition, "NumberWindings", args.NumberWindings, "PlotColor", args.PlotColor);
            obj.IsSpaceDependent = false;
            if isa(currentFunction, "function_handle")
                obj.IsTimeDependent = true;
            else
                obj.IsTimeDependent = false;
            end
            obj.updateExcitation()
        end

        function updateExcitation(obj)
            X = obj.CircuitInterface.getX();
            % reduction for active indices if excitation is not set for all regions which belong to the material
            [~, ~, indices] = obj.ParentMaterial.extractMeshSpace(horzcat(obj.CircuitInterface.Phases.Regions));
            obj.RHS = X(indices);
        end

        function J = getCurrentDensity(obj, t, x, ~, ~, reg)
            if obj.IsTimeDependent
                current = obj.ExcitationFunction(t);
            else
                current = obj.ExcitationFunction;
            end
            % find correct phase
            for iPhase = 1:numel(obj.CircuitInterface.Phases)
                nWind = obj.CircuitInterface.NumberWindings;
                if ismember(reg, obj.CircuitInterface.Phases(iPhase).Regions)
                    area = obj.CircuitInterface.Phases(iPhase).Area;
                    direction = obj.CircuitInterface.Phases(iPhase).Direction;
                    J = direction*nWind*current/area * ones(size(x));
                    break;
                end
            end
        end

        function Pv = getLossDensity(obj, t, x, ~, ~, reg)
            Pv = zeros(size(x));
        end
    end
end