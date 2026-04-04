classdef MAT < EQS_Element
    properties
        Density;           % Material Density [kg/m^3]
        CostPerKG;         % Material Cost ~ [Euro/kg]
        FillFactor;        % Value in [0,1] second material has air properties
        IsLinear;
        PlotColor;
        PlotAlpha;
    end
    properties (Hidden)
        Region, RegionNumbers;
        Space, Mesh;
        Excitations = struct('Excitation', {}, 'Indices', {});
    end

    methods (Access = public)
        function obj = MAT(region, regionNumbers, args)
            arguments
                region;
                regionNumbers (1, :) double;
                args.CostPerKG = 0;
                args.Density = 0;
                args.FillFactor = 1;
                args.IsLinear = true;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7,0.7,0.7];
            end
            % check if constructor has already been called to not call twice (fix due to inheritance structure)
            if isempty(obj.Mesh) 
                obj.Region = region;
                obj.RegionNumbers = regionNumbers;
                obj.Density = args.Density;
                obj.CostPerKG = args.CostPerKG;
                obj.FillFactor = args.FillFactor;
                obj.IsLinear = args.IsLinear;
                obj.PlotAlpha = args.PlotAlpha;
                obj.PlotColor = args.PlotColor;
                elementNumbers = region.getRegionNumbers(regionNumbers);
                obj.Mesh = MESH_2D(region.MeshesEval(elementNumbers), "Length", region.Length);
                obj.Space = SPACE_2D(region.SpacesEval(elementNumbers), region.Spaces.gnum(elementNumbers), region.Spaces.ncomp);
                obj.NumberDOF = 0;                          % material has no intrinsic dofs but writes to the region dofs
                region.setMaterial(obj, regionNumbers);     % assign material to region
            end
        end

        function setDensity(obj, rho)
            obj.Density = rho;
        end

        function rho = getDensity(obj)
            rho = obj.Density;
        end
        
        function setCostperKG(obj, cost)
                    obj.CostPerKG = cost;
        end

        function cost = getCostperKG(obj)
            cost = obj.CostPerKG;
        end
        
        function setFillFactor(obj, fillFactor)
            obj.FillFactor = fillFactor;
        end

        function fillFactor = getFillFactor(obj)
            fillFactor = obj.FillFactor;
        end
        
        function setLinear(obj, trueFalse)
            arguments
                obj
                trueFalse (1,1) logical
            end
            obj.IsLinear = trueFalse;
        end

        function setPlotColor(obj, col)
            obj.PlotColor = col;
        end

        function col = getPlotColor(obj)
            col = obj.PlotColor;
        end

        function setPlotAlpha(obj, alpha)
            obj.PlotAlpha = alpha;
        end

        function alpha = getPlotAlpha(obj)
            alpha = obj.PlotAlpha;
        end

        function area = getArea(obj)
            area = int_Omega(obj.Mesh)*obj.Region.Symmetry;
        end

        function volume = getVolume(obj)
            volume = obj.Mesh.length*obj.getArea();
        end

        function mass = getMass(obj)
            mass = obj.getDensity()*obj.getVolume()*obj.getFillFactor();
        end

        function cost = getCost(obj)
            cost = obj.getCostperKG()*obj.getMass();
        end

        function inertia = getInertia(obj)
            r2dA = sum(obj.Mesh.jacdet.*obj.Mesh.quad_weights .* reshape((obj.Mesh.geo_map(1, :, :).^2 + obj.Mesh.geo_map(2, :, :).^2) , obj.Mesh.nqn, obj.Mesh.nel), 'all');
            inertia = obj.Region.Symmetry*obj.Density*obj.FillFactor*obj.Mesh.length*r2dA;
        end

        function resetExcitations(obj)
            obj.Excitations = struct('Excitation', {}, 'Indices', {});
            obj.Region.Klin = [];
            obj.Region.Flin = [];
        end

        function addExcitation(obj, excitation)
            pos = numel(obj.Excitations)+1;
            excitation.Name = inputname(2);
            obj.Excitations(pos).Excitation = excitation;
        end

        % function for extracting a subspace of the mesh/space
        function [submesh, subspace, indices] = extractMeshSpace(obj, regionNumbers)
            assert(all(ismember(regionNumbers, obj.RegionNumbers)), "Can only extract subspaces of regions that belong to the material!");
            subRegions = obj.Region.getRegionNumbers(regionNumbers);
            submesh = MESH_2D(obj.Region.MeshesEval(subRegions), "Length", obj.Region.Length);
            if nargout > 1
                subspace = SPACE_2D(obj.Region.SpacesEval(subRegions), obj.Region.Spaces.gnum(subRegions), obj.Region.Spaces.ncomp);
            end
            if nargout > 2
                [~, ~, indices] = intersect(subspace.gnum, obj.Space.gnum);
            end
        end
    end
end