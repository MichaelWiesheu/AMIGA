% MESH_2D: generic storage class for all mesh related quantities
%
% OUTPUT:
%
%   obj:    MESH_2D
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


classdef MESH_2D

    properties
        rdim;
        ndim;
        nqn;
        nel;
        geo_map;
        geo_map_jac;
        quad_weights;
        quad_nodes;
        jacdet;
        length;
        map, map_jac, map_det;
        normal;
    end

     methods
        function obj = MESH_2D(meshEval, args)
            arguments
                meshEval,
                args.Length = 1;
            end
            jacdet_cell = cellfun(@(s) s.jacdet, meshEval, 'UniformOutput', false);
            quad_nodes_cell = cellfun(@(s) s.quad_nodes, meshEval, 'UniformOutput', false);
            geo_map_cell = cellfun(@(s) s.geo_map, meshEval, 'UniformOutput', false);
            geo_map_jac_cell = cellfun(@(s) s.geo_map_jac, meshEval, 'UniformOutput', false);
            nel_cell = cellfun(@(s) s.nel, meshEval, 'UniformOutput', false);

            % condense meshes
            obj.jacdet = cat(2, jacdet_cell{:});
            obj.quad_nodes = cat(3, quad_nodes_cell{:});
            obj.geo_map = cat(3, geo_map_cell{:});
            obj.geo_map_jac = cat(4, geo_map_jac_cell{:});
            obj.length = args.Length;
            obj.nel = sum(cat(1, nel_cell{:}));
            obj.nqn = meshEval{1}.nqn; % assume that all elements have same nqn
            obj.rdim = meshEval{1}.rdim;
            obj.ndim = meshEval{1}.ndim;

            if isfield(meshEval{1}, 'quad_weights') || isprop(meshEval{1}, 'quad_weights')
                quad_weights_cell = cellfun(@(s) s.quad_weights, meshEval, 'UniformOutput', false);
                obj.quad_weights = cat(2, quad_weights_cell{:});
            end
            if isfield(meshEval{1}, 'normal') || isprop(meshEval{1}, 'normal')
                normal_cell = cellfun(@(s) s.normal, meshEval, 'UniformOutput', false);
                obj.normal = cat(3, normal_cell{:});
            end
        end
     end
end
