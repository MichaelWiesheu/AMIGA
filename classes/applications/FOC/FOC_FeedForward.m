% FOC_FeedForward: feed-forward compensation of current controller outputs through an analytical model
%
% INPUT:
%
%   currentController:   FOC_CurrentControl
%   rotation:            rotational element that provides the angle (e.g. ROT_HarmonicMortaring)
%   dqCurrents:          FOC elements that provides the d-q currents (e.g. FOC_UVW_DQ)
%
%   args.Ld             d axis inductance
%   args.Lq             q axis inductance
%   args.PsiPM          magnet flux linkage
%   args.PP             pole pairs
% 
%
% OUTPUT:
%
%   obj:    FOC_FeedForward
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


classdef FOC_FeedForward < EQS_Element
    properties (Access = public)
        CurrentController;
        Rotation;
        DQcurrents;
        Ld, Lq, PsiPM, PP;
        vdDOF, vqDOF, omegaDOF, idDOF, iqDOF;
    end

    methods
        function obj = FOC_FeedForward(currentController, rotation, dqCurrents, args)
            arguments
                currentController FOC_CurrentControl
                rotation;
                dqCurrents;
                args.Ld = 0.2e-3;
                args.Lq = 0.4e-3;
                args.PsiPM = 6.4e-3;
                args.PP = 2;
            end
            obj.CurrentController = currentController;
            obj.Rotation = rotation;
            obj.DQcurrents = dqCurrents;
            
            obj.NumberDOF = 0;
            obj.addExternalElement(currentController, [3,4]);            % only equations for vd, vq
            obj.addExternalElement(rotation, obj.Rotation.NumberDOF);    % only omega equation
            obj.addExternalElement(dqCurrents);                          % only id, iq equation
            obj.Ld = args.Ld;
            obj.Lq = args.Lq;
            obj.PsiPM = args.PsiPM;
            obj.PP = args.PP;

            obj.vdDOF = 1;
            obj.vqDOF = 2;
            obj.omegaDOF = 3;
            obj.idDOF = 4;
            obj.iqDOF = 5;
        end

        %%%%%%%% element equations
        % vd = Kp_d e_d + Ki_d E_d - omega_e*Lq*iq     -->   (vd - Kp_d e_d - Ki_d E_d) + omega_e*Lq*iq = 0
        % vq = Kp_q e_q + Ki_q E_q + omega_e*(Ld*id + Psi_PM) -->  (vq - Kp_q e_q - Ki_q E_q) - omega_e*(Ld*id + Psi_PM) = 0
        % 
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
            omega_mech = y(obj.omegaDOF);
            id = y(obj.idDOF);
            iq = y(obj.iqDOF);

            Fnonlin(obj.vdDOF) = omega_mech*obj.PP*obj.Lq*iq;
            Fnonlin(obj.vqDOF) = -omega_mech*obj.PP*(obj.Ld*id + obj.PsiPM);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOFext+obj.NumberDOF, obj.NumberDOFext+obj.NumberDOF);
            omega_mech = y(obj.omegaDOF);
            id = y(obj.idDOF);
            iq = y(obj.iqDOF);

            J(obj.vdDOF,obj.omegaDOF) = obj.PP*obj.Lq*iq;
            J(obj.vdDOF,obj.iqDOF) = omega_mech*obj.PP*obj.Lq;
            J(obj.vqDOF,obj.omegaDOF) = -obj.PP*(obj.Ld*id + obj.PsiPM);
            J(obj.vqDOF,obj.idDOF) = -omega_mech*obj.PP*obj.Ld;
        end

        function postprocess(obj, ts, ys, ysprime)

        end
    end
end