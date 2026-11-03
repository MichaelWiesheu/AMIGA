classdef MESH_2Dtri_bnd < MESH_2Dtri
    properties
        normal
    end

    methods
        function obj = MESH_2Dtri_bnd(nodes, elements, boundaryLines, args)
            arguments
                nodes (:,2) double;
                elements (:,:) double; %(:,3) double;
                boundaryLines;
                args.nGaussPoints = 10;
                args.length = 1;
            end
            % find triangles and sides that correspond to boundary lines
            [triangleNumbers, sideNumber] = getFEMboundarySides(elements(:, 1:3), boundaryLines(:, 1:2));
            side1 = sideNumber == 1;
            side2 = sideNumber == 2;
            side3 = sideNumber == 3;
            % gauss Rule
            rule = msh_gauss_nodes(args.nGaussPoints);
            gaussParam = rule{1}(1,:);
            qw = repmat(rule{1}(2,:)', [1, size(triangleNumbers, 1)]);
            qw(:, side1) = qw(:, side1)/2; % from [-1,1] to [0,1]
            qw(:, side2) = qw(:, side2)/2;
            qw(:, side3) = qw(:, side3)/2;
            % transform 1D gauss points to 2D parametric boundary side
            qn = zeros(2, size(qw, 1), size(triangleNumbers, 1)); % ndimx nqn x nel
            qn(1, :, side1) = repmat(gaussParam.*0.5 + 0.5, [1, 1, nnz(side1)]);
            qn(:, :, side2) = repmat([gaussParam.*0.5 + 0.5; -gaussParam.*0.5 + 0.5], [1, 1, nnz(side2)]);
            qn(2, :, side3) = repmat(gaussParam.*0.5 + 0.5, [1, 1, nnz(side3)]);
 
            obj@MESH_2Dtri(nodes, elements(triangleNumbers, :), "qn", qn, "qw", qw, "DegreeQuadrature", 0);
            
            % update jacdet for boundary side
            obj.jacdet(:,side1) = permute(vecnorm(obj.geo_map_jac(:, 1, :, side1), 2, 1), [3,4,1,2]);
            obj.jacdet(:,side2) = permute(vecnorm(obj.geo_map_jac(:, 1, :, side2)-obj.geo_map_jac(:, 2, :, side2), 2, 1), [3,4,1,2]);
            obj.jacdet(:,side3) = permute(vecnorm(obj.geo_map_jac(:, 2, :, side3), 2, 1), [3,4,1,2]);

            % include normals
            normalParam = zeros (obj.ndim, obj.nqn, 1, obj.nel);
            normalParam(2,:,:,side1) = -1;
            normalParam(:,:,:,side2) = repmat([1;1]/sqrt(2), [1, obj.nqn, 1, nnz(side2)]);
            normalParam(1,:,:,side3) = -1;
            JinvT = geopdes_invT__(obj.geo_map_jac);
            normal = permute(sum(JinvT.*permute(normalParam, [3,1,2,4]), 2), [1,3,4,2]);
            % normal = geopdes_prod__ (JinvT, normalParam);
            normal = reshape (normal, [obj.rdim, obj.nqn, obj.nel]);
            % normalize
            norms = reshape (geopdes_norm__ (normal), [1, obj.nqn, obj.nel]);
            obj.normal = normal./norms;
        end
    end
end
