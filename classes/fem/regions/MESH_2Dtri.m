% MESH_2Dtri: 2D triangular mesh strucutre for first and second order triangles
% 
% INPUT:
%
%   nodes                       array for all mesh vertices (nvx2) 
%   elements                    connectivity matrix (ntx3/ntx6 for linear/quadratic triangles)
%   
%   args.DegreeQuadrature       degree of the quadrature rule
%   args.length                 2D out-of-plane length
%   args.qn                     quadrature nodes in the parametric domain
%   args.qw                     quadrature weights
%
% OUTPUT:
%
%   obj:    MESH_2Dtri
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


classdef MESH_2Dtri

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
        map_inv;

        quad_param
    end

    methods
        function obj = MESH_2Dtri(nodes, elements, args)
            arguments
                nodes (:,2) double;
                elements (:,:) double; %(:,3) double;
                args.DegreeQuadrature {mustBeMember(args.DegreeQuadrature, [0,1,2])} = [];
                args.length = 1;
                args.qn = [];   % manual setting
                args.qw = [];   % manual setting
            end
            if size(elements, 2) == 3
                order = 1;
                if isempty(args.DegreeQuadrature)
                    args.DegreeQuadrature = 1;
                end
            elseif size(elements, 2) == 6
                order = 2;
                if isempty(args.DegreeQuadrature)
                    args.DegreeQuadrature = 2;
                end
            else
                error('MESH_2Dtri: Only first and second order elements are implemented!');
            end

            switch args.DegreeQuadrature
                case 0
                    nqn = 1;
                    qn = {1/3, 1/3};
                    qw = 1/2;
                case 1
                    nqn = 3;
                    qn = {[1/6, 2/3, 1/6], [1/6, 1/6, 2/3]};
                    qw = [1/6; 1/6; 1/6];
                case 2
                    nqn = 6;
                    qn = {[0.445948490915965, 0.445948490915965, 0.108103018168070, 0.091576213509771, 0.091576213509771, 0.816847572980459], ...
                          [0.445948490915965, 0.108103018168070, 0.445948490915965, 0.091576213509771, 0.816847572980459, 0.091576213509771]};
                    qw = [0.111690794839006; 0.111690794839006; 0.111690794839006; 0.054975871827661; 0.054975871827661; 0.054975871827661];
                otherwise
                    error('MESH_2Dtri: Quadrature rule not yet implemented with degree %i', args.DegreeQuadrature);
            end
            if ~isempty(args.qn) && ~isempty(args.qw)
                qn = args.qn;
                qw = args.qw;
                nqn = size(qw, 1);
            end

            obj.length = args.length;

            obj.rdim = 2;
            obj.ndim = 2;
            obj.nqn = nqn;
            obj.nel = size(elements, 1);
            if order == 1
                ax = nodes(elements(:, 1), 1);
                ay = nodes(elements(:, 1), 2);
                bx = nodes(elements(:, 2), 1);
                by = nodes(elements(:, 2), 2);
                cx = nodes(elements(:, 3), 1);
                cy = nodes(elements(:, 3), 2);
                
                vals = permute(cat(3, [bx-ax, cx-ax], [by-ay, cy-ay]), [3,2,1]);
                rhs = permute([ax, ay], [2,1]);
                % PTS: 2xnpts (x nel)
                obj.map = @(PTS) permute(sum(vals.*permute(PTS, [4,1,3,2]), 2), [1,4,3,2]) + permute(rhs, [1,3,2]);
                obj.map_jac = @(PTS) repmat(permute(vals, [1,2,4,3]), [1, 1, size(PTS, 2)]);
                obj.map_det = @(PTS) repmat(permute(abs((bx-ax).*(cy-ay) - (by-ay).*(cx-ax)), [2,1]), [size(PTS, 2), 1]);
                
                lhs = permute(cat(3, [cy-ay, ay-by], [ax-cx, bx-ax]) ./ ((bx-ax).*(cy-ay) - (by-ay).*(cx-ax)), [2,3,1]);
                obj.map_inv = @(PTS) permute(sum(lhs.*permute((PTS - permute(cat(3, ax,ay), [3,2,1])), [4,1,3,2]), 2), [1,4,3,2]);
            elseif order == 2
                % all node positions
                X = cat(3, nodes(elements(:,1), :), nodes(elements(:,2), :), nodes(elements(:,3), :), ...
                           nodes(elements(:,4), :), nodes(elements(:,5), :), nodes(elements(:,6), :));
                % all parametric basis functions
                N = @(PTS) cat(1, (1 - PTS(1,:,:) - PTS(2,:,:)).*(1 - 2*PTS(1,:,:) - 2*PTS(2,:,:)), ...
                                  PTS(1,:,:).*(2*PTS(1,:,:) - 1), ... 
                                  PTS(2,:,:).*(2*PTS(2,:,:) - 1), ...
                                  4*PTS(1,:,:).*(1 - PTS(1,:,:) - PTS(2,:,:)), ...
                                  4*PTS(1,:,:).*PTS(2,:,:), ... 
                                  4*PTS(2,:,:).*(1 - PTS(1,:,:) - PTS(2,:,:)));
                obj.map = @(PTS) permute(sum(N(PTS).* permute(X, [3,4,1,2]), 1), [4,2,3,1]);

                Nderx = @(PTS) cat(1, 4*(PTS(1,:,:) + PTS(2,:,:)) - 3, ...
                                      4*PTS(1,:,:) - 1, ...
                                      zeros(size(PTS(1,:,:))), ...
                                      4*(1 - 2*PTS(1,:,:) - PTS(2,:,:)), ...
                                      4*PTS(2,:,:), ...
                                      -4*PTS(2,:,:));
                Ndery = @(PTS) cat(1, 4*(PTS(1,:,:) + PTS(2,:,:)) - 3, ...
                                      zeros(size(PTS(1,:,:))), ...
                                      4*PTS(2,:,:) - 1, ...
                                      -4*PTS(1,:,:), ...
                                      4*PTS(1,:,:), ...
                                      4*(1 - PTS(1,:,:) - 2*PTS(2,:,:)));
                obj.map_jac = @(PTS) cat(2, permute(sum(Nderx(PTS).*permute(X, [3,4,1,2]), 1), [4,1,2,3]), ...
                                            permute(sum(Ndery(PTS).*permute(X, [3,4,1,2]), 1), [4,1,2,3]));

                obj.map_det = @(PTS) abs(geopdes_det__(obj.map_jac(PTS)));

                % Keep inverse as if linear for simplified vector plots
                ax = nodes(elements(:, 1), 1);
                ay = nodes(elements(:, 1), 2);
                bx = nodes(elements(:, 2), 1);
                by = nodes(elements(:, 2), 2);
                cx = nodes(elements(:, 3), 1);
                cy = nodes(elements(:, 3), 2);
                lhs = permute(cat(3, [cy-ay, ay-by], [ax-cx, bx-ax]) ./ ((bx-ax).*(cy-ay) - (by-ay).*(cx-ax)), [2,3,1]);
                obj.map_inv = @(PTS) permute(sum(lhs.*permute((PTS - permute(cat(3, ax,ay), [3,2,1])), [4,1,3,2]), 2), [1,4,3,2]);
            end
            % check if quadrature is externally given
            if iscell(qn)
                obj.quad_param = [qn{1}; qn{2}]; 
                obj.quad_nodes = repmat(obj.quad_param, [1, 1, obj.nel]);
            else
                obj.quad_param = qn;
                obj.quad_nodes = qn;
            end
            if size(qw, 2) == 1
                obj.quad_weights = repmat(qw, [1, obj.nel]);
            else
                obj.quad_weights = qw;
            end

            obj.geo_map = obj.map(obj.quad_param);
            obj.geo_map_jac = obj.map_jac(obj.quad_param);
            obj.jacdet = obj.map_det(obj.quad_param);
        end
    end
end
