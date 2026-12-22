% CPL_HarmonicMortaring_LIN: general implementation of harmonic mortaring rotor-stator-coupling 
%                            for LINEAR motion in x-direction
%
% INPUT:
%
%   region1           rotating region (e.g. IGA_RegionMagnetic, FEM_RegionMagnetic)
%   sides1            boundary numbers for the coupling of region1
%   region2           static region (e.g. IGA_RegionMagnetic, FEM_RegionMagnetic)
%   sides2            boundary numbers for the coupling of region2
% 
%   args.MaterialParameter           material parameter at the interface (typically mu0)
%   args.nGaussPoints                gauss quadrature points per element
%   args.tolerance                   checks if regions are really gapped with args.tolerance
%
% OUTPUT:
%
%   obj:    CPL_HarmonicMortaring_LIN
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


classdef CPL_HarmonicMortaring_LIN < EQS_Element
    properties
        MaterialParameter;
        Region1, Region2;
        CouplingInterface1, CouplingInterface2;
        a1DOFs, a2DOFs, couplingDOFs;
        TranlationFunction;
        Sgn1, Sgn2;         % Sign that determins which region is outer/inner
    end

    methods
        function obj = CPL_HarmonicMortaring_LIN(region1, sides1, region2, sides2, args)
            arguments
                region1 {mustBeA(region1, {'FEM_Region', 'IGA_Region'})};
                sides1 (1,:) double;
                region2 {mustBeA(region2, {'FEM_Region', 'IGA_Region'})};
                sides2 (1,:) double;
                args.MaterialParameter = 1/(4*pi*1e-7);
                args.nGaussPoints = [];
                args.tolerance = 1e-10;
            end

            obj.MaterialParameter = args.MaterialParameter;
            if isa(region1, "IGA_Region")
                obj.CouplingInterface1 = IGA_CouplingInterface_LIN(region1, region1.getBoundaryPatchNumbers(sides1));
            else
                obj.CouplingInterface1 = FEM_CouplingInterface_LIN(region1, sides1, args.nGaussPoints);
            end
            if isa(region2, "IGA_Region")
                obj.CouplingInterface2 = IGA_CouplingInterface_LIN(region2, region2.getBoundaryPatchNumbers(sides2));
            else
                obj.CouplingInterface2 = FEM_CouplingInterface_LIN(region2, sides2, args.nGaussPoints);
            end
            
            if abs(obj.CouplingInterface1.Ypos - obj.CouplingInterface2.Ypos) > args.tolerance
                warning('CPL_HarmonicMortaring_LIN: y-position of coupling interfaces are different! \t Radius 1: %.10g \t Radius 2: %.10g \t Difference: %.10g \n', obj.CouplingInterface1.Ypos, obj.CouplingInterface2.Ypos, abs(obj.CouplingInterface1.Ypos - obj.CouplingInterface2.Ypos));
            end
            if region1.Symmetry ~= region2.Symmetry
                warning('CPL_HarmonicMortaring_LIN: Symmetry of regions is not identical. Make sure this is intended');
            end
            if abs(obj.CouplingInterface1.InterfaceLength - obj.CouplingInterface2.InterfaceLength) > args.tolerance
                warning('CPL_HarmonicMortaring_LIN: Different interface length of region 1 and region 2! \t Length 1: %.10g \t Length 2: %.10g \t Difference: %.10g \n', obj.CouplingInterface1.InterfaceLength, obj.CouplingInterface2.InterfaceLength, abs(obj.CouplingInterface1.InterfaceLength - obj.CouplingInterface2.InterfaceLength));
            end
            % check which region is upper and lower by comparing the first region
            p1 = region1.getRegionCenter(1, true);
            p2 = region2.getRegionCenter(1, true);
            if p1(2) < p2(2)
                obj.Sgn1 = 1;
                obj.Sgn2 = -1;
            elseif p1(2) > p2(2)
                obj.Sgn1 = -1;
                obj.Sgn2 = 1;
            else
                warning('CPL_HarmonicMortaring_LIN: Could not automatically detect lower and upper regions!');
            end
            
            obj.Region1 = region1;
            obj.Region2 = region2;
            obj.addExternalElement(region1)
            if region1 ~= region2
                obj.addExternalElement(region2)
            else
                warning('CPL_HarmonicMortaring_LIN: You are coupling the same element to itself! This will results in wrong plots for translated geometries and possibly a wrong sign in the force!');
            end
        end

        function setHarmonics(obj, type, args)
            arguments
                obj 
                type {mustBeMember(type, ["automatic", "manual"])};
                args.SinValues = [];
                args.CosValues = [];
                args.SymmetryType {mustBeMember(args.SymmetryType, ["periodic", "antiperiodic", "none"])} = "none";
                args.Symmetry = [];
                args.IncludeOffset (1,1) logical = false;
                args.DofRatio = 0.6;
            end
            if type == "manual"
                sinValues = args.SinValues;
                cosValues = args.CosValues;
            elseif type == "automatic"
                if isempty(args.Symmetry)
                    args.Symmetry = obj.Region1.Symmetry; % use symmetry defined by rotor
                    fprintf('CPL_HarmonicMortaring: Symmetry automatically set to %i. \n', args.Symmetry);
                end
                maxDofs = args.DofRatio*min(obj.CouplingInterface1.NumberBoundaryDOFs, obj.CouplingInterface2.NumberBoundaryDOFs);
                nharm = maxDofs/2;
                if args.SymmetryType == "periodic"
                    % harmonics = 1:nharm;
                    harmonics = args.Symmetry:args.Symmetry:args.Symmetry*nharm;
                elseif args.SymmetryType == "antiperiodic"
                    % harmonics = 0.5:1:nharm;
                    harmonics = args.Symmetry/2:args.Symmetry:args.Symmetry*nharm;
                else
                    % harmonics = 1:nharm;
                    harmonics = 1:nharm;
                end
                sinValues = harmonics;
                if args.IncludeOffset
                    if args.SymmetryType == "antiperiodic"
                        warning("CPL_HarmonicMortaring: You specified an antiperiodic condition AND to include a possible offset at the interface. For antiperiodc conditions, this offset will always be zeros.")
                    end
                    cosValues = [0, harmonics];
                else
                    if args.SymmetryType == "periodic"
                        warning("CPL_HarmonicMortaring: You specified a periodic condition AND not to include a possible offset at the interface. The values at the interface will be zero in average, which might not be intended for periodic problems.")
                    end
                    cosValues = harmonics;
                end
            end
            assert(all(sinValues>0), 'CPL_HarmonicMortaring: All sine values must be >= 1');
            obj.CouplingInterface1.setHarmonics(cosValues, sinValues);
            obj.CouplingInterface2.setHarmonics(cosValues, sinValues);
            obj.NumberDOF = numel(obj.CouplingInterface1.HarmonicsCos) + numel(obj.CouplingInterface1.HarmonicsSin);
            obj.a1DOFs = 1:obj.Region1.NumberDOF;
            if obj.Region1 == obj.Region2
                obj.a2DOFs = obj.a1DOFs;
            else
                obj.a2DOFs = obj.Region1.NumberDOF+(1:obj.Region2.NumberDOF);
            end
            obj.couplingDOFs = obj.NumberDOFext+(1:obj.NumberDOF);
        end

        function setTranslation(obj, xPos)
            obj.CouplingInterface1.setTranslation(xPos);
            % rotate region
            obj.Region1.Translation = xPos;
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            if ~isempty(obj.TranlationFunction)
                obj.setTranslation(obj.TranlationFunction(t))
            end
            % Nonlinear because matrix can change with rotation angle
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Knonlin(obj.a1DOFs, obj.couplingDOFs) = obj.Sgn1*obj.CouplingInterface1.CouplingMatrix * obj.MaterialParameter * obj.Region1.Length;
            Knonlin(obj.couplingDOFs, obj.a1DOFs) = obj.Sgn1*obj.CouplingInterface1.CouplingMatrix' * obj.MaterialParameter * obj.Region1.Length;

            if nargout == 2
                Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Klin(obj.a2DOFs, obj.couplingDOFs) = obj.Sgn2*obj.CouplingInterface2.CouplingMatrix * obj.MaterialParameter * obj.Region2.Length;
                Klin(obj.couplingDOFs, obj.a2DOFs) = obj.Sgn2*obj.CouplingInterface2.CouplingMatrix' * obj.MaterialParameter * obj.Region2.Length;
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
            if nargout == 2
                Flin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
            end
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ~)
            a1 = ys(obj.a1DOFs, :);
            a2 = ys(obj.a2DOFs, :);
            obj.Solution.Time = ts;
            obj.Solution.Values = ys(obj.couplingDOFs, :);
            obj.Solution.Force = zeros(size(ts));
            obj.Region1.Solution.Translation = zeros(1, numel(ts));
            for iT = 1:numel(ts)
                t = ts(iT);
                if ~isempty(obj.TranlationFunction)
                    obj.setTranslation(obj.TranlationFunction(t));
                    obj.Region1.Solution.Translation(iT) = obj.TranlationFunction(t);
                end
                obj.Solution.Force(iT) = obj.MaterialParameter*a1(:,iT)'*obj.CouplingInterface1.CouplingMatrixDer*obj.Solution.Values(:,iT)*obj.Region1.Length*obj.Region1.Symmetry;
            end
        end

        function plotSolution(obj)
            figure()
            plot(obj.Solution.Time, obj.Solution.Force, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            ylabel("Force (N)")
            xlabel("Time (s)")
            grid on
        end

        function plotCouplingValues(obj, t)
            arguments
                obj 
                t = 0;
            end
            figure(30);
            idxcos = mod(obj.CouplingInterface1.CouplingIndices, 2) == 1;
            idxsin = mod(obj.CouplingInterface1.CouplingIndices, 2) == 0;
            if isscalar(obj.Solution.Time)
                cosValues = obj.Solution.Values(idxcos);
                sinValues = obj.Solution.Values(idxsin);
            else
                cosValues = interp1(obj.Solution.Time, obj.Solution.Values(idxcos,:)', t)';
                sinValues = interp1(obj.Solution.Time, obj.Solution.Values(idxsin,:)', t)';
            end
            xlims = [min(obj.CouplingInterface1.HarmonicsAll)-1, max(obj.CouplingInterface1.HarmonicsAll)+1];
            subplot(2,1,1)
            bar(obj.CouplingInterface1.HarmonicsCos, cosValues);
            xticks(obj.CouplingInterface1.HarmonicsCos);
            xlim(xlims);
            title("Cos Values");
            subplot(2,1,2)
            bar(obj.CouplingInterface1.HarmonicsSin, sinValues);
            xticks(obj.CouplingInterface1.HarmonicsSin);
            xlim(xlims);
            title("Sin Values");
        end
    end
end