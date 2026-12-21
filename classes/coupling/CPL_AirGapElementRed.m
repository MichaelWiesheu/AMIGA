% CPL_AirGapElementRed: same as CPL_AirGapElement but the coupling DOFs are removed with a Schur complement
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


classdef CPL_AirGapElementRed < CPL_AirGapElement
    properties
        KFinv;
        NumberInt;  % replaces NumberDOF, as they are removed
    end

    methods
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
            cellargs = namedargs2cell(args);
            setHarmonics@CPL_AirGapElement(obj, type, cellargs{:});
            obj.NumberInt = obj.NumberDOF;
            obj.NumberDOF = 0;
            obj.KFinv = inv(obj.KF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            if ~isempty(obj.RotationFunction)
                obj.setRotationAngle(obj.RotationFunction(t))
            end
            Klin = sparse(obj.NumberDOFext, obj.NumberDOFext);
            Knonlin = sparse(obj.NumberDOFext, obj.NumberDOFext);

            B1 = obj.CouplingInterface1.CouplingMatrix*obj.Region1.Length;
            B2 = obj.CouplingInterface2.CouplingMatrix*obj.Region2.Length;
            Knonlin(obj.a1DOFs, obj.a1DOFs) = B1*obj.C1*(obj.KF\(obj.D1'*B1'));
            Knonlin(obj.a1DOFs, obj.a2DOFs) = B1*obj.C1*(obj.KF\(obj.D2'*B2'));
            Knonlin(obj.a2DOFs, obj.a1DOFs) = B2*obj.C2*(obj.KF\(obj.D1'*B1'));
            Knonlin(obj.a2DOFs, obj.a2DOFs) = B2*obj.C2*(obj.KF\(obj.D2'*B2'));
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Values = zeros(obj.NumberInt, numel(ts));
            art = ys(obj.a1DOFs, :);
            ast = ys(obj.a2DOFs, :);
            obj.Region1.Solution.RotationAngle = zeros(1, numel(ts));
            for iValue = 1:numel(ts)
                t = ts(iValue);
                if ~isempty(obj.RotationFunction)
                    obj.setRotationAngle(obj.RotationFunction(t))
                    obj.Region1.Solution.RotationAngle(iValue) = obj.RotationFunction(t);
                end
                B1 = obj.CouplingInterface1.CouplingMatrix*obj.Region1.Length;
                B2 = obj.CouplingInterface2.CouplingMatrix*obj.Region2.Length;
                obj.Solution.Values(:, iValue) = obj.Xsym*(obj.KF\(obj.D1'*B1'*art(:,iValue) + obj.D2'*B2'*ast(:,iValue)));
            end
            obj.Solution.Torque = obj.calcTorqueCoupling(obj.Solution.Values);
        end
    end
end