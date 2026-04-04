% classdef MAT_Magnet_OPT < MAT_Magnet & MAT_OPT
%     properties (Access = public)
%         AngleFunction;
%         AngleParameter;
%     end
% 
%     methods (Access = public)
%         function obj = MAT_Magnet_OPT(region, regionNumbers, angle, args)
%             arguments
%                 region 
%                 regionNumbers 
%                 angle
%                 args.AngleFunction = [];        % optionally if angle changes: function for the angle
%                 args.AngleParameter = [];       % optionally if angle changes: parameter name that is used in AngleFunction
%                 args.Remanence = 1;
%                 args.RelativePermeability = 1.05;
%             end
%             obj@MAT_Magnet(region, regionNumbers, angle, "Remanence", args.Remanence, "RelativePermeability", args.RelativePermeability);
%             obj@MAT_OPT(region, regionNumbers); % unneeded call to not throw errors, will be ignored.
%             obj.AngleFunction = args.AngleFunction;
%             obj.AngleParameter = args.AngleParameter;
%         end
% 
%         function optimizationUpdate(obj, x)
%             optimizationUpdate@MAT_OPT(obj, x);
%             % update remanence direction
%             if ~isempty(obj.AngleFunction) && ~isempty(obj.AngleParameter)
%                 indAngle = findStructName(obj.OptimizationParameters, obj.AngleParameter);
%                 angle = obj.AngleFunction(x(indAngle));
%                 obj.Angle = @(x,y) ones(size(x))* angle;
%             end
%         end
% 
%         function dedx = partial_e_partial_x(obj, t, x, y)
%             dedx = partial_e_partial_x@MAT_OPT(obj, t, x, y);
% 
%             if ~isempty(obj.Region.dCdP)
%                 dCdP = obj.Region.dCdP(obj.SpaceGeo.gnum, :, :);
% 
%                 if obj.IsLinearMAG == true
%                     nu = obj.getReluctivity();
%                     dedx = dedx - obj.Mesh.length*nu*int_D_DP_gradu_u_gradv(obj.Space, obj.Space, obj.SpaceGeo, obj.Mesh, y, dCdP);
%                 else
%                     error("Nonlinear permanent magnet material not yet implemented");
%                 end
% 
%                 dedx = dedx + obj.Mesh.length*int_D_DP_gradv_Hc_bot(obj.Space, obj.SpaceGeo, obj.Mesh, dCdP, obj);
%             end
% 
%             % change of RHS due to change of magnetization direction
%             if ~isempty(obj.AngleFunction) && ~ isempty(obj.AngleParameter)
%                 % Find angle index
%                 indAngle = findStructName(obj.OptimizationParameters, obj.AngleParameter);
%                 angle = obj.AngleFunction(x(indAngle));
%                 % Numerical evaluation how parameter changes angle
%                 Step = (obj.OptimizationParameters(indAngle).Max - obj.OptimizationParameters(indAngle).Min)*1e-4;
%                 dAngledP = (obj.AngleFunction(x(indAngle)+Step) - angle)/Step;
%                 dedx(:, indAngle) = dedx(:, indAngle) + obj.Mesh.length*dAngledP*int_d_dalpha_gradv_Br_bot(obj.Space, obj.Mesh, obj);
%             end
%         end
%     end
% end