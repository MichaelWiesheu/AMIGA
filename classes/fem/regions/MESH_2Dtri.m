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
                args.DegreeQuadrature {mustBeMember(args.DegreeQuadrature, [0,1,2])} = 1; % TBD CHOOSE THIS AUTOMATICALLY?
                args.length = 1;
                args.qn = [];   % manual setting
                args.qw = [];   % manual setting
            end
            if size(elements, 2) == 3
                order = 1;
            elseif size(elements, 2) == 6
                order = 2;
            else
                error('MESH_2Dtri: Only first and second order elements implemented!');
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
                    nqn = 4;
                    qn = {[1/3, 1/5, 3/5, 1/5], [1/3, 1/5, 1/5, 3/5]};
                    qw = [-27/96; 25/96; 25/96; 25/96];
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
