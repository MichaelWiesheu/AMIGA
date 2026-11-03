% space for integrator regimes

classdef SPACE_2Dtri

    properties
        connectivity;
        ndof;
        % dofs_ornt = [];
        gnum
        nsh_max;
        % degree = 1;
        ncomp = 1; % TBD get this when importing
        rdim = 2;
        bsx_func;
        bsx_func_der;
        shape_functions
        shape_function_gradients;
        degree;
    end

    methods
        function obj = SPACE_2Dtri(mesh2D, elements)
            arguments
                mesh2D MESH_2Dtri;
                elements (:,:) double;
            end
   
            if size(elements, 2) == 3
                obj.degree = 1;
                obj.nsh_max = 3;
                obj.bsx_func = @(xi, eta) cat(2, 1 - xi - eta, xi, eta);
                obj.bsx_func_der = @(xi, eta) cat(1, cat(3, -ones(size(xi)), ones(size(xi)), zeros(size(xi))),...
                    cat(3, -ones(size(xi)), zeros(size(xi)), ones(size(xi))));
            elseif size(elements, 2) == 6
                obj.degree = 2;
                obj.nsh_max = 6;
                obj.bsx_func = @(xi, eta) cat(2, (1 - xi - eta).*(1-2*xi-2*eta), xi.*(2*xi-1), eta.*(2*eta-1), ...
                                                 4*xi.*(1-xi-eta), 4*xi.*eta, 4*eta.*(1-xi-eta));
                obj.bsx_func_der = @(xi, eta) cat(1, ...
                    cat(3, 4*(xi+eta)-3, 4*xi-1, zeros(size(xi)), 4*(1-2*xi-eta), 4*eta, -4*eta),...
                    cat(3, 4*(xi+eta)-3, zeros(size(xi)), 4*eta-1, -4*xi, 4*xi, 4*(1-xi-2*eta)));
            else
                error('SPACE_2Dtri: only degree 1 and 2 implemented');
            end
            obj.ncomp = 1;
            obj.connectivity = zeros(obj.nsh_max, mesh2D.nel);
            [obj.gnum, ~,  obj.connectivity(:)] = unique(elements');
            obj.ndof = numel(obj.gnum);
            
            xi = permute(mesh2D.quad_nodes(1,:,:), [2,1,3]);
            eta = permute(mesh2D.quad_nodes(2,:,:), [2,1,3]);
            obj.shape_functions = obj.bsx_func(xi, eta);
            % gradNihat: dim x nqn x N x nel
            gradNihat = obj.bsx_func_der(permute(xi, [2,1,4,3]), permute(eta, [2,1,4,3]));
            % Jinv: dim x dim x nqn x nel
            Jinv = pageinv(mesh2D.map_jac(mesh2D.quad_param));
            obj.shape_function_gradients = sum(permute(Jinv, [2,3,5,4,1]).*permute(gradNihat, [5,2,3,4,1]), 5);
        end
    end
end
