classdef MAT_Magnet < MAT_Magnetic
    properties (Access = public)
        Br;
        Angle;
        Hc;
    end
    methods (Access = public)
        function obj = MAT_Magnet(region, number, remanenceDirection, args)
            arguments
                region;
                number;
                remanenceDirection;
                args.CostPerKG = 50;
                args.Density = 7600;
                args.PlotAlpha = 1;
                args.PlotColor = "#00715E";
                args.FEMMname = [];
                % additional attributes
                args.Conductivity = 1e6;
                args.RelativePermeability = 1.05;
                args.Remanence = 1;
            end
            obj@MAT_Magnetic(region, number, "CostPerKG", args.CostPerKG, "Conductivity", args.Conductivity, "Density", args.Density, ...
                "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor, "RelativePermeability", args.RelativePermeability, "FEMMname", args.FEMMname);
            
            obj.Br = args.Remanence;

            if isnumeric(remanenceDirection)
                obj.Angle = @(x,y) ones(size(x))*remanenceDirection;
            elseif isa(remanenceDirection, 'function_handle') && nargin(remanenceDirection) == 2
                obj.Angle = remanenceDirection;
            else
                error("MAT_Magnet:The remanence direction must be either a scalar or a function depending on x and y");
            end
        end
        
        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.Space.ndof, 1);
            if nargout == 2
                Flin = obj.Mesh.length*int_gradv_Br_bot(obj.Space, obj.Mesh, obj);
            end
        end

        % overwrite and extend basic import from isotropic material
        % function loadFEMMmaterial(obj, femmName)
        %     obj.Name = femmName;
        %     materialStruct = parseFEMMmagnetic(femmName);
        %     if isempty(materialStruct)
        %         error('MAT_Magnetic: FEMM Material not found');
        %     end
        %     obj.setConductivity(materialStruct.Sigma*1e6);
        %     obj.setRelativePermeability(materialStruct.Mu_x);
        %     obj.setCoercivity(materialStruct.H_c);
        %     % obj.Br = 
        %     if isempty(materialStruct.BH)
        %         obj.IsLinearMAG = true;
        %     else
        %         obj.IsLinearMAG = false;
        %         BHsymmetric = [flip(-materialStruct.BH(2:end, :), 1); materialStruct.BH];
        %         obj.Bvalues = BHsymmetric(:,1)';
        %         obj.Hvalues = BHsymmetric(:,2)' - obj.Hc;
        %         % 
        %         obj.fitHBspline(true);
        %     end
        % end

        function setCoercivity(obj, Hc)
            obj.Hc = Hc;
        end
        
        function [Bx, By] = getRemanence(obj, x, y)
            Bx = cos(obj.Angle(x,y))*obj.Br;
            By = sin(obj.Angle(x,y))*obj.Br;
        end

        function [Hx, Hy] = getMagneticFieldStrength(obj, Bx, By, x, y)
            alpha = obj.Angle(x,y);
            nu = obj.getReluctivity((Bx.^2+By.^2).^0.5);
            Hx = nu.*(Bx - obj.Br*cos(alpha));
            Hy = nu.*(By - obj.Br*sin(alpha));
        end

        function E = getEnergyDensity(obj, Bx, By, x, y)
            alpha = obj.Angle(x,y);
            % rotation in reference system
            Balpha = Bx.*cos(alpha) + By.*sin(alpha);
            Bbeta = -Bx.*sin(alpha) + By.*cos(alpha);

            % linear for now
            Brem = obj.Br;

            B = (Bx.^2+By.^2).^0.5;
            nu = obj.getReluctivity(B); 
            % int(B.dH) from Br to Balpha. see https://www.femm.info/wiki/PMEnergy#ref3
            E = 0.5.*nu.*(Balpha - Brem).^2 + 0.5.*nu.*Bbeta.^2; 
        end

        function C = getCoenergyDensity(obj, Bx, By, x, y)
            alpha = obj.Angle(x,y);
            % rotation in reference system
            Balpha = Bx.*cos(alpha) + By.*sin(alpha);
            Bbeta = -Bx.*sin(alpha) + By.*cos(alpha);

            % linear for now
            B = (Bx.^2+By.^2).^0.5;
            nu = obj.getReluctivity(B); 
            % int(H.dB) from -Hc to H. see https://www.femm.info/wiki/PMEnergy#ref3
            C = 0.5.*nu.*Balpha.^2 + 0.5.*nu.*Bbeta.^2; 
        end
    end
end