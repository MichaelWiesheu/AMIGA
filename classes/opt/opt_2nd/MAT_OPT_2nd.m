classdef MAT_OPT_2nd < MAT_OPT & OPT_Element_2nd
    properties (Access = public)
        
    end

    methods (Access = public)
        function obj = MAT_OPT_2nd(region, regionNumbers, args)
            arguments
                region;
                regionNumbers;
                args.Density = 0;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7, 0.7, 0.7];
            end
            obj@MAT_OPT(region, regionNumbers, "Density", args.Density, "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor);
        end

        function Lxx = function_Lxx(obj, t, x, y, z)
            Lxx = zeros(obj.NumberOptimizationParameters, obj.NumberOptimizationParameters, obj.NumberOptimizationResponses);
            
            indArea = findStructName(obj.OptimizationResponses, "Area");
            if ~isempty(indArea) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indArea) = obj.Region.Symmetry*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end
            indVolume = findStructName(obj.OptimizationResponses, "Volume");
            if ~isempty(indVolume) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indVolume) = obj.Region.Symmetry*obj.Mesh.length*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end
            indMass = findStructName(obj.OptimizationResponses, "Mass");
            if ~isempty(indMass) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indMass) = obj.Region.Symmetry*obj.Mesh.length*obj.getDensity()*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end
            indCost = findStructName(obj.OptimizationResponses, "Cost");
            if ~isempty(indCost) && ~isempty(obj.Region.dCdP)
                Lxx(:, :, indCost) = obj.Region.Symmetry*obj.Mesh.length*obj.getDensity()*obj.getCostperKG()*int_D_DP_DP_Omega(obj.SpaceGeo, obj.Mesh, obj.Region.dCdP(obj.SpaceGeo.gnum, :, :), obj.Region.d2CdP2(obj.SpaceGeo.gnum, :, :, :));
            end

            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element_2nd")
                    Lxx_el = obj.Excitations(iExc).Excitation.function_Lxx(t, x, y, z);
                    if ~isempty(Lxx_el)
                        Lxx = Lxx + Lxx_el;
                    end
                end
            end
        end

        function Lxy = function_Lxy(obj, t, x, y, z)
            if obj.NumberOptimizationResponses == 0 || obj.NumberOptimizationParameters == 0
                Lxy = zeros(obj.NumberOptimizationParameters, obj.Space.ndof, obj.NumberOptimizationResponses);
            else
                Lxy = sptensor([], [], [obj.NumberOptimizationParameters, obj.Space.ndof, obj.NumberOptimizationResponses]);
            end

            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element_2nd")
                    Lxy_el = obj.Excitations(iExc).Excitation.function_Lxy(t, x, y, z);
                    if ~isempty(Lxy_el)
                        Lxy = Lxy + Lxy_el;
                    end
                end
            end
        end

        function Lyy = function_Lyy(obj, t, x, y, z)
            if obj.NumberOptimizationResponses == 0
                Lyy = zeros(obj.Space.ndof, obj.Space.ndof, obj.NumberOptimizationResponses);
            else
                Lyy = sptensor([],[], [obj.Space.ndof, obj.Space.ndof, obj.NumberOptimizationResponses]);
            end

            for iExc = 1:numel(obj.Excitations)
                if isa(obj.Excitations(iExc).Excitation, "OPT_Element_2nd")
                    Lyy_el = obj.Excitations(iExc).Excitation.function_Lyy(t, x, y, z);
                    if ~isempty(Lyy_el)
                        Lyy = Lyy + Lyy_el;
                    end
                end
            end
        end
    end
end