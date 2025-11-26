classdef MAT_OPT < MAT & OPT_Element
    properties (Access = public)
        SpaceGeo
    end

    methods (Access = public)
        function obj = MAT_OPT(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
                args.Density = 0;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7,0.7,0.7];
            end
            obj@MAT(region, regionNumbers, "Density", args.Density, "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor);
        end

        function optimizationUpdate(obj, x)
            % update spaces and meshes for new geometry
            elementNumbers = obj.Region.getRegionNumbers(obj.RegionNumbers);
            obj.Mesh = MESH_2D(obj.Region.MeshesEval(elementNumbers), "length", obj.Region.Length);
            obj.Space = SPACE_2D(obj.Region.SpacesEval(elementNumbers), obj.Region.Spaces.gnum(elementNumbers), obj.Region.Spaces.ncomp);
            obj.SpaceGeo = SPACE_2D(obj.Region.SpacesGeoEval(elementNumbers), obj.Region.SpacesGeo.gnum(elementNumbers), obj.Region.Spaces.ncomp);
        
            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element")
                    obj.Excitations(iExc).Excitation.optimizationUpdate(x);
                end
            end
        end

        function r = responses(obj, t, x, y)
            r = zeros(obj.NumberOptimizationResponses, 1);
            if obj.NumberOptimizationResponses == 0 
                return 
            end
            indArea = findStructName(obj.OptimizationResponses, "Area");
            if ~isempty(indArea) 
                r(indArea) = obj.getArea();
            end
            indVolume = findStructName(obj.OptimizationResponses, "Volume");
            if ~isempty(indVolume)
                r(indVolume) = obj.getVolume();
            end
            indMass = findStructName(obj.OptimizationResponses, "Mass");
            if ~isempty(indMass)
                r(indMass) = obj.getMass();
            end
            indCost = findStructName(obj.OptimizationResponses, "Cost");
            if ~isempty(indCost)
                r(indCost) = obj.getCost();
            end
        end

        function drdy = partial_r_partial_y(obj, t, x, y)
            drdy = sparse(obj.NumberOptimizationResponses, obj.Space.ndof);
        end

        function drdx = partial_r_partial_x(obj, t, x, y)
            drdx = zeros(obj.NumberOptimizationResponses, obj.NumberOptimizationParameters);
            
            indArea = findStructName(obj.OptimizationResponses, "Area");
            if ~isempty(indArea) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum,:,:);
                drdx(indArea, :) = int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end
            indVolume = findStructName(obj.OptimizationResponses, "Volume");
            if ~isempty(indVolume) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum,:,:);
                drdx(indVolume, :) = obj.Mesh.length*int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end
            indMass = findStructName(obj.OptimizationResponses, "Mass");
            if ~isempty(indMass) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum,:,:);
                drdx(indMass, :) = obj.getDensity()*obj.Mesh.length*int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end
            indCost = findStructName(obj.OptimizationResponses, "Cost");
            if ~isempty(indCost) && ~isempty(obj.Region.dCdP)
                dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum,:,:);
                drdx(indCost, :) = obj.getCostperKG()*obj.getDensity()*obj.Mesh.length*int_D_DP_Omega(obj.SpaceGeo, obj.Mesh, dCdP)';
            end
        end

        function dedx = partial_e_partial_x(obj, t, x, y)
            dedx = zeros(obj.Space.ndof, obj.NumberOptimizationParameters);

            for iEXC = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iEXC).Excitation, "OPT_Element")
                    dedx = dedx + obj.Excitations(iEXC).Excitation.partial_e_partial_x(t, x, y);
                end
            end
        end
    end
end