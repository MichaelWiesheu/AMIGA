% MAT_Mechanical_OPT: equation element for magnetoquasistatic magnetic optimization
%
%   material = MAT_Mechanical_OPT(region, regionNumbers, args);
%
% INPUT:
%
%   region:          object holding FE spaces and meshes (IGA_Region_OPT)
%   regionNumbers:   array holding the region numbers that the material is set to
%   args:            additional arguments that define the material
%
% OUTPUT:
%
%   obj:    MAT_Mechanical_OPT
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


classdef MAT_Mechanical_OPT < MAT_Mechanical & MAT_OPT
    properties
        
    end

    methods (Access = public)
        function obj = MAT_Mechanical_OPT(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
                args.CostPerKG = 0;
                args.Density = 0;
                args.PlotAlpha = 1;
                args.PlotColor = [0.5, 0.5, 0.5];
                args.PoissonRatio = 0.3;
                args.ElasticityModulus = 200e6;
                args.Type {mustBeMember(args.Type, ["PlaneStress", "PlaneStrain"])} = "PlaneStress"; 
            end
            args = namedargs2cell(args);
            obj@MAT_Mechanical(region, regionNumbers, args{:});
            obj@MAT_OPT(region, regionNumbers); % unneeded call to not throw errors, will be ignored.
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.NumberOptimizationResponses, obj.Space.ndof);
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = partial_e_partial_x@MAT_OPT(obj, t, x, y);

            if ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                if obj.IsLinearMECH == true
                    C = obj.getC();
                    dedx = dedx + obj.Mesh.length*int_D_DP_ev_C_eu_u(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, C, y, dCdP);
                else
                    error("MAT_Mechanical_OPT: Nonlinear material non implemented!");
                end
            end
        end
        
        % int(sig_mises)^p dA
        function int_sig_p = getStressPenalized(obj ,y, sigma_max, penalization)
            C = obj.getC(); 
            int_sig_p = int_stress_p(obj.Space, obj.Mesh, C, y, sigma_max, penalization);
        end

        function int_d_du_sig_p = getStressPenalizedDer(obj, y, sigma_max, penalization)
            C = obj.getC(); 
            int_d_du_sig_p = int_d_du_stress_p(obj.Space, obj.Mesh, C, y, sigma_max, penalization);
        end

        function int_d_dx_sig_p = getStressPenalizedDerP(obj, y, sigma_max, penalization)
            int_d_dx_sig_p = zeros(obj.Space.ndof, obj.NumberOptimizationParameters);
            C = obj.getC(); 
            if ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                int_d_dx_sig_p = int_D_DP_stress_p(obj.Space, obj.SpaceGeo, obj.Mesh, C, y, sigma_max, penalization, dCdP);
            end
        end
    end
end