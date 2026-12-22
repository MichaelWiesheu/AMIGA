% MAT_Magnetic_OPT_2nd: extension of MAT_Magnetic_OPT for second order optimization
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


classdef MAT_Magnetic_OPT_2nd < MAT_Magnetic_OPT & MAT_OPT_2nd
    
    methods (Access = public)
        function obj = MAT_Magnetic_OPT_2nd(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
            end
            arguments (Repeating)
                args;
            end
            % args = namedargs2cell(args);
            obj@MAT_Magnetic_OPT(region, regionNumbers, args{:});
            obj@MAT_OPT_2nd(region, regionNumbers); % unneeded call to not throw errors, will be ignored.
        end

        function Lxx = function_Lxx(obj, t, x, y, z)
            Lxx = function_Lxx@MAT_OPT_2nd(obj, t, x, y, z);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");

            if  ~isempty(obj.Region.dCdP) && ~isempty(indTorque)
                z_T = z(:, indTorque);
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                d2CdP2 = obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :);
               
                if obj.IsLinear
                    nu = obj.getReluctivity();
                    dT = obj.Mesh.length*nu*int_D_DP_DP_gradu_u_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, d2CdP2);
                else
                    dT = obj.Mesh.length*int_D_DP_DP_gradu_u_nu_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, d2CdP2, obj);
                end
                
                Lxx(:, :, indTorque) = dT;

                % change of RHS due to change of magnetization direction
                if ~isempty(obj.MagnetizationFunction) && ~ isempty(obj.MagnetizationParameter)
                    % Find angle index
                    indAngle = findStructName(obj.OptimizationParameters, obj.MagnetizationParameter);
                    angle = obj.MagnetizationFunction(x(indAngle));
                    % Numerical evaluation how parameter changes angle
                    Step = (obj.OptimizationParameters(indAngle).Max - obj.OptimizationParameters(indAngle).Min)*1e-4;
                    dAngledP = (obj.MagnetizationFunction(x(indAngle)+Step) - angle)/Step;
                    d2AngledP2 = (obj.MagnetizationFunction(x(indAngle)+Step) - 2*angle + obj.MagnetizationFunction(x(indAngle)-Step))/(Step^2);
                    
                    % d_alpha_d_alpha
                    cont_1 =   obj.Mesh.length*dAngledP^2*z_T'*int_gradv_Hc_bot(obj.Space, obj.Mesh, obj); %  d2_dalpha2
                    cont_2 = - obj.Mesh.length*d2AngledP2.*z_T'*int_d_dalpha_gradv_Hc_bot(obj.Space, obj.Mesh, obj);
                    % d_alpha_dP
                    cont_3 = - obj.Mesh.length*dAngledP*z_T'*int_D_DP_d_alpha_gradv_Hc_bot(obj.Space, obj.SpaceGeo, obj.Mesh, dCdP, obj);

                    Lxx(indAngle, indAngle, indTorque) = Lxx(indAngle, indAngle, indTorque) + cont_1 + cont_2;
                    % Lxx(indAngle, indAngle, indTorque) = Lxx(indAngle, indAngle, indTorque) + cont_1 + cont_2 + cont_3(indAngle);
                    Lxx(indAngle, :, indTorque) = Lxx(indAngle, :, indTorque) + cont_3;
                    Lxx(:, indAngle, indTorque) = Lxx(:, indAngle, indTorque) + cont_3';
                    Lxx(indAngle, indAngle, indTorque) = Lxx(indAngle, indAngle, indTorque) - cont_3(indAngle);
                end
            end
        end

        function Lxy = function_Lxy(obj, t, x, y, z)
            Lxy = function_Lxy@MAT_OPT_2nd(obj, t, x, y, z);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(obj.Region.dCdP) && ~isempty(indTorque)
                z_T = z(:, indTorque);
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);

                if obj.IsLinear
                    nu = obj.getReluctivity();
                    dT = obj.Mesh.length*nu*int_D_DP_gradu_u_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, z_T, dCdP);
                else
                    dT = obj.Mesh.length*int_D_DY_DP_gradu_u_nu_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, obj) ...;
                       + obj.Mesh.length*int_D_DP_gradu_nu_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, obj);
                end
                Lxy(:, :, indTorque) = sptensor(dT');
            end
        end

        function Lyy = function_Lyy(obj, t, x, y, z)
            Lyy = function_Lyy@MAT_OPT_2nd(obj, t, x, y, z);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(indTorque)
                z_T = z(:, indTorque);
                if ~obj.IsLinear
                    Lyy(:, :, indTorque) = sptensor(obj.Mesh.length*int_D_DY_DY_gradu_u_nu_gradv_v(obj.Space, obj.Space, obj.Mesh, y, z_T, obj));
                end
            end
        end
    end
end