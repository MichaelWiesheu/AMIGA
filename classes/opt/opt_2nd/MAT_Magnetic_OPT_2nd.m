classdef MAT_Magnetic_OPT_2nd < MAT_Magnetic_OPT & MAT_OPT_2nd
    
    methods (Access = public)
        function obj = MAT_Magnetic_OPT_2nd(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
                args.FEMMname = [];
                args.LaminationThickness = 0;
                args.FillFactor = 1;
                args.PlotColor = [0.9, 0.3, 0.4];
            end
            args = namedargs2cell(args);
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
               
                if obj.IsLinearMAG
                    nu = obj.getReluctivity();
                    dT = - obj.Mesh.length*nu*int_D_DP_DP_gradu_u_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, d2CdP2);
                else
                    dT = - obj.Mesh.length*int_D_DP_DP_gradu_u_nu_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, d2CdP2, obj);
                end
                
                Lxx(:, :, indTorque) = dT;
            end
        end

        function Lxy = function_Lxy(obj, t, x, y, z)
            Lxy = function_Lxy@MAT_OPT_2nd(obj, t, x, y, z);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(obj.Region.dCdP) && ~isempty(indTorque)
                z_T = z(:, indTorque);
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);

                if obj.IsLinearMAG
                    nu = obj.getReluctivity();
                    dT = - obj.Mesh.length*nu*int_D_DP_gradu_u_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, z_T, dCdP);
                else
                    dT = - obj.Mesh.length*int_D_DY_DP_gradu_u_nu_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, obj) ...;
                         - obj.Mesh.length*int_D_DP_gradu_nu_gradv_v(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, z_T, dCdP, obj);
                end
                Lxy(:, :, indTorque) = sptensor(dT');
                % Lxy(:, :, indTorque) = dT';
            end
        end

        function Lyy = function_Lyy(obj, t, x, y, z)
            Lyy = function_Lyy@MAT_OPT_2nd(obj, t, x, y, z);

            indTorque = findStructName(obj.OptimizationResponses, "Torque");
            if ~isempty(indTorque)
                z_T = z(:, indTorque);
                if ~obj.IsLinearMAG
                    Lyy(:, :, indTorque) = sptensor(- obj.Mesh.length*int_D_DY_DY_gradu_u_nu_gradv_v(obj.Space, obj.Space, obj.Mesh, y, z_T, obj));
                end
            end
        end
    end
end