% EXC_CurrentSine_OPT: extension of EXC_CurrentSine for optimization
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


classdef EXC_CurrentSine_OPT < EXC_CurrentSine & OPT_Element
    properties
        dCurrent_dIApp;
        dCurrent_dPhase0;
    end

    methods
        function obj = EXC_CurrentSine_OPT(material, phasesStruct, iPeak, omega, uvwshift, phase0, args)
            arguments
                material 
                phasesStruct 
                iPeak 
                omega 
                uvwshift 
                phase0
                args.NumberWindings = 1;
                args.PlotColor = [0,0,0];
            end
           obj@EXC_CurrentSine(material, phasesStruct, iPeak, omega, uvwshift, phase0, "NumberWindings", args.NumberWindings, "PlotColor", args.PlotColor);
           obj.dCurrent_dIApp = @(t) sin(obj.Omega*t + obj.UVWshift + obj.Phase0);
           obj.dCurrent_dPhase0 = @(t) obj.IApp*cos(obj.Omega*t + obj.UVWshift + obj.Phase0);
        end

        function r = responses(obj, t, x, y)
            r = zeros(obj.ParentRegion.NumberOptimizationResponses, 1);
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.ParentRegion.NumberOptimizationResponses, obj.ParentRegion.NumberDOF);
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            drdx = sparse(obj.ParentRegion.NumberOptimizationResponses, obj.ParentRegion.NumberOptimizationParameters);
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = sparse(obj.ParentMaterial.Space.ndof, obj.ParentMaterial.NumberOptimizationParameters);

            indCurrent = findStructName(obj.ParentRegion.OptimizationParameters, "IApp");
            if indCurrent > 0
                dedx(:, indCurrent) = dedx(:, indCurrent) - obj.dCurrent_dIApp(t)*obj.CircuitInterface.getX();
            end
            
            indPhase0 = findStructName(obj.ParentRegion.OptimizationParameters, "Phase0");
            if indPhase0 > 0
                dedx(:, indPhase0) = dedx(:, indPhase0) - obj.dCurrent_dPhase0(t)*obj.CircuitInterface.getX();
            end
        end

        function optimizationUpdate(obj, x)
            if ~isempty(obj.ParentRegion.dCdP)
                obj.updateExcitation(); 
            end
            % TBD CHECK IF THERE IS GEOMETRY-FUNCTION of PARENT-ELEMENT
            % If so: update, adjust also derivatives for change in coil size
            

            % Update current
            indCurrent = findStructName(obj.ParentRegion.OptimizationParameters, "IApp");
            if indCurrent > 0
                obj.IApp = x(indCurrent);
            end
            % Update phase
            indPhase0 = findStructName(obj.ParentRegion.OptimizationParameters, "Phase0");
            if indPhase0 > 0
                obj.Phase0 = x(indPhase0);
            end
        end
    end
end