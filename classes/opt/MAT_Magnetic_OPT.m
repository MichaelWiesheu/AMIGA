classdef MAT_Magnetic_OPT < MAT_Magnetic & MAT_OPT
    properties 
    
    end

    methods (Access = public)
        function obj = MAT_Magnetic_OPT(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
                args.CostPerKG = 0;
                args.Density = 0;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7,0.7,0.7];
                % additional attributes
                args.FEMMname = [];
                args.RelativePermeability = 1;
                args.Conductivity = 0;
                args.IsLinear (1,1) logical = true;
                args.LaminationThickness = 0;
                args.FillFactor = 1;
            end
            args = namedargs2cell(args);
            obj@MAT_Magnetic(region, regionNumbers, args{:});
            obj@MAT_OPT(region, regionNumbers); % unneeded call to not throw errors, will be ignored.
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = partial_e_partial_x@MAT_OPT(obj, t, x, y);

            if ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
                if obj.IsLinearMAG == true
                    nu = obj.getReluctivity();
                    dedx = dedx - obj.Mesh.length*nu*int_D_DP_gradu_u_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, dCdP);
                else
                    dedx = dedx - obj.Mesh.length*int_D_DP_gradu_u_nu_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, dCdP, obj);
                end
            end
        end
    end
end