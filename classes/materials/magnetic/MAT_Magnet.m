classdef MAT_Magnet < MAT_Magnetic & MAT_Mechanical
    properties (Access = public)
        Br;
        Angle;
    end
    methods (Access = public)
        function obj = MAT_Magnet(region, number, remanenceDirection, args)
            arguments
                region;
                number;
                remanenceDirection;
                args.Remanence = 1;
                args.RelativePermeability = 1.05;
            end
            obj@MAT_Magnetic(region, number);
            obj.MuRel = args.RelativePermeability;
            obj.Br = args.Remanence;
            if isnumeric(remanenceDirection)
                obj.Angle = @(x,y) ones(size(x))*remanenceDirection;
            elseif isa(remanenceDirection, 'function_handle') && nargin(remanenceDirection) == 2
                obj.Angle = remanenceDirection;
            else
                error("MAT_Magnet:The remanence direction must be either a scalar or a function depending on x and y");
            end
            % Standard values
            obj.CostPerKG = 50;
            obj.MuRel = 1.05;
            obj.Sigma = 1/(1.4e-6);
            obj.Rho = 7600;
            obj.PlotColor = "#00715E";
            obj.Nu = 0.3;
            obj.E = 180e9;
        end
        
        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.Space.ndof, 1);
            if nargout == 2
                Flin = obj.Mesh.length*int_gradv_Br_bot(obj.Space, obj.Mesh, obj);
            end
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
    end
end