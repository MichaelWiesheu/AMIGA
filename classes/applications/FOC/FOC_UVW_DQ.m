% FOC_UVW_DQ: uvw to dq transformation (Park)
%
% INPUT:
%
%   UVWelement:          FOC element that provides u-v-w reference values (e.g. currents from FOC_CurrentExtract)
%   Rotation:            rotational element that provides the angle (e.g. ROT_HarmonicMortaring)
%
%   args.PP              pole pairs
%   args.ZeroPhase       offset angle of the motor, such that the direct axis is aligned
%
%
% OUTPUT:
%
%   obj:    FOC_UVW_DQ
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


classdef FOC_UVW_DQ < EQS_Element
    properties (Access = public)
        UVWelement;
        Rotation;
        ZeroPhase;
        PP;
        thetaDOF;
        dDOF, qDOF;
        uDOF, vDOF, wDOF;
    end

    methods
        function obj = FOC_UVW_DQ(UVWelement, rotation, args)
            arguments
                UVWelement
                rotation
                args.PP = 2;
                args.ZeroPhase = 0;
            end
            obj.NumberDOF = 2;
            obj.addExternalElement(UVWelement);
            obj.Rotation = rotation;
            thetaDOF = obj.Rotation.NumberDOF-1;
            obj.addExternalElement(rotation, thetaDOF);
            obj.UVWelement = UVWelement;
            obj.uDOF = 1;
            obj.vDOF = 2;
            obj.wDOF = 3;
            obj.thetaDOF = 4;
            obj.dDOF = 5;
            obj.qDOF = 6;
            obj.PP = args.PP;
            obj.ZeroPhase = args.ZeroPhase;
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            pp = obj.PP;
            theta = y(obj.thetaDOF);
            Knonlin(obj.dDOF, obj.uDOF) =  2/3*cos(pp*(theta-obj.ZeroPhase));
            Knonlin(obj.dDOF, obj.vDOF) =  2/3*cos(pp*(theta-obj.ZeroPhase)-2*pi/3);
            Knonlin(obj.dDOF, obj.wDOF) =  2/3*cos(pp*(theta-obj.ZeroPhase)-4*pi/3);
            Knonlin(obj.qDOF, obj.uDOF) = -2/3*sin(pp*(theta-obj.ZeroPhase));
            Knonlin(obj.qDOF, obj.vDOF) = -2/3*sin(pp*(theta-obj.ZeroPhase)-2*pi/3);
            Knonlin(obj.qDOF, obj.wDOF) = -2/3*sin(pp*(theta-obj.ZeroPhase)-4*pi/3);
            
            Knonlin(obj.dDOF, obj.dDOF) = -1;
            Knonlin(obj.qDOF, obj.qDOF) = -1;

            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            pp = obj.PP;
            theta = y(obj.thetaDOF);
            vu = y(obj.uDOF);
            vv = y(obj.vDOF);
            vw = y(obj.wDOF);
            J(obj.dDOF, obj.thetaDOF) = -pp*2/3*sin(pp*(theta-obj.ZeroPhase))*vu ...
                                        -pp*2/3*sin(pp*(theta-obj.ZeroPhase)-2*pi/3)*vv ...
                                        -pp*2/3*sin(pp*(theta-obj.ZeroPhase)-4*pi/3)*vw;
            J(obj.qDOF, obj.thetaDOF) = -pp*2/3*cos(pp*(theta-obj.ZeroPhase))*vu ...
                                        -pp*2/3*cos(pp*(theta-obj.ZeroPhase)-2*pi/3)*vv ...
                                        -pp*2/3*cos(pp*(theta-obj.ZeroPhase)-4*pi/3)*vw;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Vu = ys(obj.uDOF, :);
            obj.Solution.Vv = ys(obj.vDOF, :);
            obj.Solution.Vw = ys(obj.wDOF, :);
            obj.Solution.Vd = ys(obj.dDOF, :);
            obj.Solution.Vq = ys(obj.qDOF, :);
        end

        function plotSolution(obj)
            figure()
            subplot(2,1,1)
            hold on
            plot(obj.Solution.Time, obj.Solution.Vd, "Color", TUDa_getColor("1b"), LineWidth=0.5, LineStyle="--");
            plot(obj.Solution.Time, obj.Solution.Vq, "Color", TUDa_getColor("3b"), LineWidth=0.5, LineStyle="--");
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            legend(["VdRef", "VqRef"]);
            grid on

            subplot(2,1,2)
            hold on
            plot(obj.Solution.Time, obj.Solution.Vu, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            plot(obj.Solution.Time, obj.Solution.Vv, "Color", TUDa_getColor("3b"), LineWidth=1.5);
            plot(obj.Solution.Time, obj.Solution.Vw, "Color", TUDa_getColor("5b"), LineWidth=1.5);
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            legend(["Vu", "Vv", "Vw"]);
            grid on
        end
    end
end