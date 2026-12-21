% FOC_CurrentControl: equation element representing a PI current controller
%
% INPUT:
%
%   Iref:               object that stores the reference d-q currents as first and second unknowns (e.g. FOC_MTPA_Table)
%   
%   args.Kp_d:          proportional gain for direct axis
%   args.Ki_d:          integral gain for direct axis
%   args.Kp_q:          proportional gain for quadrature axis
%   args.Ki_q:          integral gain for quadrature axis
%
% OUTPUT:
%
%   obj:    FOC_CurrentControl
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


classdef FOC_CurrentControl < EQS_Element
    properties
        ReferenceCurrent;
        Kp_d, Ki_d      % Direct Axis Gains
        Kp_q, Ki_q      % Quadrature Axis Gains
    end

    methods
        function obj = FOC_CurrentControl(Iref, args)
            arguments
                Iref
                args.Kp_d = 10;
                args.Ki_d = 200;
                args.Kp_q = 10;
                args.Ki_q = 200;
            end
            obj.addExternalElement(Iref);
            obj.ReferenceCurrent = Iref;
            obj.Kp_d = args.Kp_d;
            obj.Ki_d = args.Ki_d;
            obj.Kp_q = args.Kp_q;
            obj.Ki_q = args.Ki_q;
            obj.NumberDOF = 4; % E_d, E_q, vd, vq
        end

        %%%%%%%% element equations
        % y(1) = id_ref 
        % y(2) = iq_ref 
        % e_d = id_ref - i_d            e_d - id_ref + i_d = 0
        % e_q = iq_ref - i_d            e_q - iq_ref + i_d = 0
        % vd = Kp_d e_d + Ki_d E_d      vd - Kp_d e_d - Ki_d E_d = 0
        % vq = Kp_q e_q + Ki_q E_q      vq - Kp_q e_q - Ki_q E_q = 0
        % 
        % i_d, i_q set externally
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Mlin(3, 3) = 1;
                Mlin(4, 4) = 1;
                Mlin(5, 3) = -obj.Kp_d;
                Mlin(6, 4) = -obj.Kp_q;
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            if nargout == 2
                Klin = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
                Klin(3, 1) = -1;
                Klin(4, 2) = -1;
                Klin(5, 3) = -obj.Ki_d;
                Klin(5, 5) = 1;
                Klin(6, 4) = -obj.Ki_q;
                Klin(6, 6) = 1;
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
            Flin = sparse(obj.NumberDOFext+obj.NumberDOF, 1);
        end

        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
        end

        %%%%%%%% postprocessing
        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.IdRef = ys(1,:);
            obj.Solution.IqRef = ys(2,:);
            obj.Solution.ErrIntD = ys(3,:);
            obj.Solution.ErrIntQ = ys(4,:);
            obj.Solution.VdRef = ys(5,:);
            obj.Solution.VqRef = ys(6,:);
        end

        function plotSolution(obj)
            figure("Name", "Current Controller")
            subplot(1,2,1)
            hold on
            plot(obj.Solution.Time, obj.Solution.Id, "Color", TUDa_getColor("1b"), LineWidth=0.5, LineStyle="-");
            plot(obj.Solution.Time, obj.Solution.Iq, "Color", TUDa_getColor("3b"), LineWidth=0.5, LineStyle="-");
            plot(obj.Solution.Time, obj.Solution.IdRef, "Color", TUDa_getColor("5b"), LineWidth=0.5, LineStyle="--");
            plot(obj.Solution.Time, obj.Solution.IqRef, "Color", TUDa_getColor("7b"), LineWidth=0.5, LineStyle="--");
            ylabel("Current (A)")
            xlabel("Time (s)")
            legend(["Id", "Iq", "IdRef", "IqRef"]);
            grid on

            subplot(1,2,2)
            hold on
            plot(obj.Solution.Time, obj.Solution.VdRef, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            plot(obj.Solution.Time, obj.Solution.VqRef, "Color", TUDa_getColor("3b"), LineWidth=1.5);
            ylabel("Voltage (V)")
            xlabel("Time (s)")
            legend(["Vd", "Vq"]);
            grid on

            % subplot(3,3,1)
            % hold on
            % plot(obj.Solution.Time, obj.Solution.ErrIntD, "Color", TUDa_getColor("1b"), LineWidth=1.5);
            % plot(obj.Solution.Time, obj.Solution.ErrIntQ, "Color", TUDa_getColor("3b"), LineWidth=1.5);
            % ylabel("Error ")
            % xlabel("Time (s)")
            % legend(["Errd", "Errq"]);
            % grid on
        end
    end
end

