classdef test_MAT_Magnet_nonlin < handle
    properties (Access = public)
        Br;
        Angle;
        Hc;
        Mu0 = 4*pi*1e-7;
        IsLinearMAG;
        Bvalues, Hvalues;
        HBspline, HBsplineDer;
        RelativePermeability;
    end
    methods (Access = public)
        function obj = test_MAT_Magnet_nonlin()

        end

        % overwrite and extend basic import from isotropic material
        function loadFEMMmaterial(obj, femmName)
            materialStruct = parseFEMMmagnetic(femmName);
            if isempty(materialStruct)
                error('MAT_Magnetic: FEMM Material not found');
            end
            obj.setRelativePermeability(materialStruct.Mu_x);
            obj.setCoercivity(materialStruct.H_c);
            % obj.Br = 
            if isempty(materialStruct.BH)
                obj.IsLinearMAG = true;
            else
                obj.IsLinearMAG = false;
                BHsymmetric = [flip(-materialStruct.BH(2:end, :), 1); materialStruct.BH];
                obj.Bvalues = BHsymmetric(:,1)';
                obj.Hvalues = BHsymmetric(:,2)' - obj.Hc;
                % 
                obj.fitHBspline(true);
            end
            BHspline = pchip(obj.Hvalues, obj.Bvalues);
            obj.Br = ppval(BHspline, 0);
        end

        function setRelativePermeability(obj, mur)
            obj.RelativePermeability = mur;
        end


        % overwrite to extend to extrapolate to both sides
        function fitHBspline(obj, extendBH)
            arguments
                obj 
                extendBH (1,1) logical = true;
            end
            % extend B and H manually by three linear points for smooth extrapolation of vacuum permeability
            if extendBH
                deltaH = obj.Hvalues(end) - obj.Hvalues(1);
                deltaB = obj.Mu0*deltaH;
                obj.Hvalues = [obj.Hvalues(1) - deltaH*(1:3), obj.Hvalues, obj.Hvalues(end) + deltaH*(1:3)];
                obj.Bvalues = [obj.Bvalues(1) - deltaB*(1:3), obj.Bvalues, obj.Bvalues(end) + deltaB*(1:3)];
            end
            obj.HBspline = pchip(obj.Bvalues, obj.Hvalues);
            obj.HBsplineDer = fnder(obj.HBspline);
        end

        function setCoercivity(obj, Hc)
            obj.Hc = Hc;
        end
    end
end