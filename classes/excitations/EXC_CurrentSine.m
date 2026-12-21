% EXC_CurrentSine: current excitation by a prescribed sine current i(t) = iPeak*sin(omega*t + uvsshift + phase0)
%
% INPUT:
%
%   material                    MAT_Magnetic
%   phaseDefinition             struct with "Regions" (containing the region numbers) and "Direction" (1/-1 for in/out)
%                               region numbers within a struct entry are connected in parallel, each struct entry is connected in
%                               series
%   iPeak                       current peak amplitude
%   omega                       angular velocity
%   uvwshift                    phase shift (e.g. -2/3 pi)
%   phase0                      phase shift
%
%   args.NumberWindings         number of windings that hold the current
%   args.PlotColor              plot color of the circuit interface
%
%
% OUTPUT:
%
%   obj:    EXC_CurrentSine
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


classdef EXC_CurrentSine < EXC_Current
    properties (Access = public)
        IApp;
        Omega;
        UVWshift;
        Phase0;
    end

    methods
        function obj = EXC_CurrentSine(material, phasesStruct, iPeak, omega, uvwshift, phase0, args)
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
            currentFunction = @(t) iPeak*sin(omega*t + uvwshift + phase0);
            obj@EXC_Current(material, phasesStruct, currentFunction, "NumberWindings", args.NumberWindings, "PlotColor", args.PlotColor)
            obj.IApp = iPeak;
            obj.Omega = omega;
            obj.UVWshift = uvwshift;
            obj.Phase0 = phase0;
            % Update current function with object values
            obj.ExcitationFunction = @(t) obj.IApp*sin(obj.Omega*t + obj.UVWshift + obj.Phase0);
        end
    end
end