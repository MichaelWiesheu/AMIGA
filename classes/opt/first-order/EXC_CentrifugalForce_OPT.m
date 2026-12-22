% EXC_CentrifugalForce_OPT: extension of EXC_CentrifugalForce for optimization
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


classdef EXC_CentrifugalForce_OPT < EXC_CentrifugalForce & EXC_OPT
    properties
        
    end

    methods
        function obj = EXC_CentrifugalForce_OPT(material, regionNumbers, omega)
            obj@EXC_CentrifugalForce(material, regionNumbers, omega)
            obj@EXC_OPT(material, regionNumbers);
        end

        function r = responses(obj, t, x, y)
            r = zeros(obj.ParentRegion.NumberOptimizationResponses, 1);
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.ParentRegion.NumberOptimizationResponses, obj.ParentRegion.NumberDOF);
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            drdx = sparse(obj.ParentRegion.NumberOptimizationResponses, obj.ParentRegion.NumberOptimizationParameters);
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = sparse(obj.ParentMaterial.Space.ndof, obj.ParentMaterial.NumberOptimizationParameters);

            dCdP = obj.ParentMaterial.Region.dCdP;
            if ~isempty(dCdP)
                dCdP_loc = dCdP(obj.ParentMaterial.SpaceGeo.gnum(obj.LocalIndicesGeo),:,:);
                dedx(obj.LocalIndices, :) = dedx(obj.LocalIndices, :) - obj.Mesh.length.*...
                    int_D_DP_omega2_r(obj.Space, obj.SpaceGeo, obj.Mesh, obj.Omega, obj.ParentMaterial.getDensity(), dCdP_loc);
            end
        end

        function optimizationUpdate(obj, x)
            optimizationUpdate@EXC_OPT(obj, x);
            m_r_omega2 = @(x,y) obj.ParentMaterial.getDensity()*obj.Omega^2 .* cat(1, reshape (x, [1, size(x)]), reshape (y, [1, size(x)]));
            obj.setValue(m_r_omega2);
        end
    end
end