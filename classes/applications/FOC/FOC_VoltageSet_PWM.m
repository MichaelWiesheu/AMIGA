% FOC_VoltageSet_PWM: forwards the requested u-v-w voltages as PWM signal to the voltage sources
%
% INPUT:
%
%   UVWelement:          FOC element that provides u-v-w unknowns (e.g. FOC_DQ_UVW)
%   SourceU:             Source element to which the voltages are written (e.g. MNA_VoltageSource)
%   SourceV:             Source element to which the voltages are written (e.g. MNA_VoltageSource)
%   SourceW:             Source element to which the voltages are written (e.g. MNA_VoltageSource)
%   vDC:                 DC voltage link
%   SwitchingRate:       inverter rate in Hz
%
%
% OUTPUT:
%
%   obj:    FOC_VoltageSet_PWM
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


classdef FOC_VoltageSet_PWM < EQS_Element
    properties (Access = public)
        UVWelement;
        vDC, rateHz;
        pen = 50;
    end

    methods
        function obj = FOC_VoltageSet_PWM(UVWelement, SourceU, SourceV, SourceW, vDC, SwitchingRate)
            obj.NumberDOF = 0;
            obj.addExternalElement(UVWelement);
            obj.addExternalElement(SourceU);
            obj.addExternalElement(SourceV);
            obj.addExternalElement(SourceW);
            obj.vDC = vDC;
            obj.rateHz = SwitchingRate;
        end

        %%%%%%%% element equations
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Flin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Fnonlin = zeros(obj.NumberDOFext+obj.NumberDOF, 1);
            Uu = y(1);
            Uv = y(2);
            Uw = y(3);

            % UuPWM = obj.vDC .*sign(Uu).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uu)/obj.vDC));
            % UvPWM = obj.vDC .*sign(Uv).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uv)/obj.vDC));
            % UwPWM = obj.vDC .*sign(Uw).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uw)/obj.vDC));
            e = obj.pen;
            UuPWM = obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uu/obj.vDC))) - obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uu/obj.vDC)));
            UvPWM = obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uv/obj.vDC))) - obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uv/obj.vDC)));
            UwPWM = obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uw/obj.vDC))) - obj.vDC .* 1./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uw/obj.vDC)));


            Fnonlin(4) = -UuPWM;
            Fnonlin(5) = -UvPWM;
            Fnonlin(6) = -UwPWM;
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);

            Uu = y(1);
            Uv = y(2);
            Uw = y(3);

            % UuPWM = obj.vDC .*sign(Uu).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uu)/obj.vDC));
            % UvPWM = obj.vDC .*sign(Uv).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uv)/obj.vDC));
            % UwPWM = obj.vDC .*sign(Uw).* (t*obj.rateHz - floor(t*obj.rateHz) < (abs(Uw)/obj.vDC));
            e = obj.pen;
            dUuPWM = e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uu/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uu/obj.vDC)) - ...
                     e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uu/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uu/obj.vDC));
            dUvPWM = e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uv/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uv/obj.vDC)) - ...
                     e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uv/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uv/obj.vDC));
            dUwPWM = e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uw/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) - Uw/obj.vDC)) - ...
                     e ./(1 + exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uw/obj.vDC)))^2 .* exp(e*(t*obj.rateHz - floor(t*obj.rateHz) + Uw/obj.vDC));

            J(4,1) = -dUuPWM;
            J(5,2) = -dUvPWM;
            J(6,3) = -dUwPWM;
            % J(4,1) = -0.5;
            % J(5,2) = -0.5;
            % J(6,3) = -0.5;
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Vu = ys(1, :);
            obj.Solution.Vv = ys(2, :);
            obj.Solution.Vw = ys(3, :);
        end
    end
end