% PMSM_MotorClass: simple equation system that has a rotor, stator, and coupling
%                  this class only facilitates plotting of fields / isolines
%
% INPUT:
%
%   rotor               rotor field, e.g. IGA_RegionMagnetic, FEM_RegionMagnetic
%   stator              stator field, e.g. IGA_RegionMagnetic, FEM_RegionMagnetic
%   coupling            e.g. CPL_HarmonicMortaring, CPL_AirGapElement
%
% OUTPUT:
%
%   obj:    PMSM_MotorClass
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


classdef PMSM_MotorClass < EQS_System
    
    properties
        Rotor
        Stator;
        Coupling;
    end
    
    methods
        function obj = PMSM_MotorClass(rotor, stator, coupling)
            obj.Rotor = rotor;
            obj.Stator = stator;
            obj.Coupling = coupling;
            obj.addElement(rotor);
            obj.addElement(stator);
            obj.addElement(coupling)
        end

        function setRotationAngle(obj, angle, unit)
            arguments
                obj 
                angle 
                unit {mustBeMember(unit, ["rad", "deg"])} = "rad";
            end
            if unit == "deg"
                angle = deg2rad(angle);
            end
            obj.Coupling.setRotationAngle(angle);
        end

        function plotGeometry(obj, t, plotRemanence, args)
            arguments
                obj
                t = 0;
                plotRemanence (1,1) logical = true;
                args.FigureName = "Geometry";
                args.ValueName = "Geometry";
                args.StoreName = "Geometry";
                args.FocusFigure (1,1) logical = true;
            end
            unpackedArgs = namedargs2cell(args);

            obj.Rotor.plotRegions(t, unpackedArgs{:});
            obj.Rotor.plotBoundary(t, "FigureName", args.FigureName, "ValueName", args.ValueName, "FocusFigure", args.FocusFigure);
            obj.Stator.plotRegions(t, unpackedArgs{:});
            obj.Stator.plotBoundary(t, "FigureName", args.FigureName, "ValueName", args.ValueName, "FocusFigure", args.FocusFigure);
            if plotRemanence
                obj.Rotor.plotVector("Remanence", t, "FigureName", args.FigureName, "ValueName", args.ValueName, "StoreName", "Remanence", "FocusFigure", args.FocusFigure, LineWidth=2);
                obj.Stator.plotVector("Remanence", t, "FigureName", args.FigureName, "ValueName", args.ValueName, "StoreName", "Remanence", "FocusFigure", args.FocusFigure, LineWidth=2);
            end
            axis equal
        end

        function plotMagneticPotentialLines(obj, t, args)
            arguments
                obj 
                t = 0;
                args.nLevels = 20;
                args.LineColor = "black";
            end
            if isscalar(obj.Solution.Time)
                allValues = [obj.Rotor.Solution.Values; obj.Stator.Solution.Values];
            else
                allValues = [interp1(obj.Rotor.Solution.Time, obj.Rotor.Solution.Values', t)'; ...
                    interp1(obj.Stator.Solution.Time, obj.Stator.Solution.Values', t)'];
            end
            limits = [min(allValues), max(allValues)];
            limits = [min([limits, -limits]), max([limits, -limits])];

            obj.Rotor.plotMagneticPotentialLines(t, "nLevels", args.nLevels, "LevelLimits", limits, "LineColor", args.LineColor);
            obj.Stator.plotMagneticPotentialLines(t, "nLevels", args.nLevels, "LevelLimits", limits, "LineColor", args.LineColor);
        end

        function plotMagneticFluxDensity(obj, t, args)
            arguments
                obj 
                t = 0
                args.cLimits = [0, 2];
                args.Scaling = 0.5;
                args.Color = "black";
                args.LineWidth = 0.5;
                args.Limits {mustBeMember(args.Limits, ["auto", "manual", "method", "mode", "padded", "tickaligned", "tight"])} = "tight";
            end
            
            obj.Rotor.plotScalar("MagneticFluxDensity", t, "FlattenPlot", true);
            hold on
            obj.Stator.plotScalar("MagneticFluxDensity", t, "FlattenPlot", true);
            
            obj.Rotor.plotBoundary(t, "FigureName", "MagneticFluxDensity", "ValueName", "MagneticFluxDensity");%, "ColorInterfaces", [1,1,1]*0.3);
            obj.Stator.plotBoundary(t, "FigureName", "MagneticFluxDensity", "ValueName", "MagneticFluxDensity");%, "ColorInterfaces", [1,1,1]*0.3);
            obj.Rotor.plotVector("MagneticFluxDensity", t, Scaling=args.Scaling, Color=args.Color, LineWidth=args.LineWidth);
            obj.Stator.plotVector("MagneticFluxDensity", t, Scaling=args.Scaling, Color=args.Color, LineWidth=args.LineWidth);
            
            c = colorbar();
            c.TickLabelInterpreter = 'latex';
            c.Label.Interpreter = 'latex';
            c.Label.String = 'Magnetic flux density (T)';
            c.FontSize = 18;
            c.Label.FontSize = 20;
            % set(c, "Visible", "off");
            clim(args.cLimits);
            set(gca,'DataAspectRatio', [1 1 1e3])
            xlim(args.Limits);
            ylim(args.Limits);
            drawnow();
        end
    end
end
