classdef EXC_OPT < EXC & OPT_Element
    properties (Access = public)
        SpaceGeo;
        LocalIndicesGeo;
    end


    methods (Access = public)
        function obj = EXC_OPT(material, regionNumbers)
            arguments
                material MAT
                regionNumbers = material.RegionNumbers;
            end
            obj@EXC(material, regionNumbers)
            [obj.SpaceGeo, obj.LocalIndicesGeo] = material.extractSpaceGeo(regionNumbers);
        end

        function optimizationUpdate(obj, x)
            [obj.Mesh, obj.Space, obj.LocalIndices] = obj.ParentMaterial.extractMeshSpace(obj.RegionNumbers);
            obj.SpaceGeo = obj.ParentMaterial.extractSpaceGeo(obj.RegionNumbers);
        end
    end
end