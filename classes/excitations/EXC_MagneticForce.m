classdef EXC_MagneticForce < EXC
    properties
        MagneticMat;
    end

    methods
        function obj = EXC_MagneticForce(material, regionNumbers, magneticMaterial)
            arguments
                material MAT_Mechanical
                regionNumbers 
                magneticMaterial MAT_Magnetic
            end
            obj@EXC(material, regionNumbers);
            obj.MagneticMat = magneticMaterial;
        end

        function [Fnonlin, Flin] = getEXCvalues(obj, t)
            Flin = zeros(obj.Space.ndof, 1);
            a = obj.MagneticMat.Solution.Values;
            % TBD assert a exists
            % TBD extract (sub?)space from magnetic material
            Fnonlin = int_maxwell_stress(obj.Space, obj.MagneticMat.Space, obj.Mesh, a, obj.MagneticMat);
        end
    end
end