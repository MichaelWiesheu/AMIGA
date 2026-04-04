% classdef MAT_Magnet < MAT_Magnetic
%     properties (Access = public)
%         Br;
%         Angle;
%         Hc=0;
%         DemagBspline, DemagBsplineDer;
%     end
%     methods (Access = public)
%         function obj = MAT_Magnet(region, number, remanenceDirection, args)
%             arguments
%                 region;
%                 number;
%                 remanenceDirection;
%                 args.CostPerKG = 50;
%                 args.Density = 7600;
%                 args.PlotAlpha = 1;
%                 args.PlotColor = "#00715E";
%                 args.FEMMname = [];
%                 % additional attributes
%                 args.Conductivity = 1e6;
%                 args.RelativePermeability = 1.05;
%                 args.Remanence = 1;
%             end
%             obj@MAT_Magnetic(region, number, "CostPerKG", args.CostPerKG, "Conductivity", args.Conductivity, "Density", args.Density, ...
%                 "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor, "RelativePermeability", args.RelativePermeability, "FEMMname", args.FEMMname);
%             if isempty(args.FEMMname)
%                 obj.Br = args.Remanence;
%                 obj.Hc = obj.Br/(obj.Mu0*obj.RelativePermeability);
%             end
% 
%             if isnumeric(remanenceDirection)
%                 obj.Angle = @(x,y) ones(size(x))*remanenceDirection;
%             elseif isa(remanenceDirection, 'function_handle') && nargin(remanenceDirection) == 2
%                 obj.Angle = remanenceDirection;
%             else
%                 error("MAT_Magnet:The remanence direction must be either a scalar or a function depending on x and y");
%             end
%         end
% 
%         function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
%             Knonlin = sparse(obj.Space.ndof, obj.Space.ndof);
%             if ~obj.IsLinearMAG && ~obj.FastRHSassembly
%                 Knonlin = - obj.Mesh.length*int_gradu_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
%             end
% 
%             if nargout == 2
%                 if obj.IsLinearMAG
%                     nu = obj.getReluctivity();
%                     Klin = - obj.Mesh.length*int_gradu_gradv(obj.Space, obj.Space, obj.Mesh, nu);
%                 else
%                     Klin = sparse(obj.Space.ndof, obj.Space.ndof);
%                 end
%             end
%         end
% 
%         function [Fnonlin, Flin] = ForceVector(obj, t, y)
%             Fnonlin = zeros(obj.Space.ndof, 1);
%             if obj.FastRHSassembly && ~obj.IsLinearMAG
%                 Fnonlin = - obj.Mesh.length*int_gradu_u_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
%             end
% 
%             if obj.IsLinearMAG
%                 % Fnonlin = sparse(obj.Space.ndof, 1);
%             else
%                 % Fnonlin = -obj.Mesh.length*int_gradv_H_bot(obj.Space, obj.Space, obj.Mesh, y, obj);
%                 Fnonlin = Fnonlin + obj.Mesh.length*int_gradv_H_bot1(obj.Space, obj.Space, obj.Mesh, y, obj);
%             end
% 
%             if nargout == 2
%                 if obj.IsLinearMAG
%                     Flin = obj.Mesh.length*int_gradv_Br_bot(obj.Space, obj.Mesh, obj);
%                 else
%                     Flin = zeros(obj.Space.ndof, 1);
%                 end
%             end
%         end
% 
%         function J = JacobianMatrix(obj, t, y)
%             if obj.IsLinearMAG
%                 J = sparse(obj.Space.ndof, obj.Space.ndof);
%             else
%                 if obj.FastRHSassembly
%                     J = - obj.Mesh.length*int_d_du_gradu_u_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
%                 else
%                     J = - obj.Mesh.length*int_del_delu_gradu_u_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
%                 end
%             end
%         end
% 
%         % overwrite and extend basic import from isotropic material
%         function loadFEMMmaterial(obj, femmName)
%             obj.Name = femmName;
%             materialStruct = parseFEMMmagnetic(femmName);
%             if isempty(materialStruct)
%                 error('MAT_Magnetic: FEMM Material not found');
%             end
%             obj.setConductivity(materialStruct.Sigma*1e6);
%             obj.setRelativePermeability(materialStruct.Mu_x);
%             obj.setCoercivity(materialStruct.H_c);
% 
%             if isempty(materialStruct.BH)
%                 obj.IsLinearMAG = true;
%                 obj.Br = obj.Hc*(obj.Mu0*obj.RelativePermeability);
%             else
%                 obj.IsLinearMAG = false;
%                 BHsymmetric = [flip(-materialStruct.BH(2:end, :), 1); materialStruct.BH];
%                 obj.Bvalues = BHsymmetric(:,1)';
%                 obj.Hvalues = BHsymmetric(:,2)' - obj.Hc;
%                 % 
%                 obj.fitHBspline(true);
%                 BHspline = pchip(obj.Hvalues, obj.Bvalues);
%                 obj.Br = ppval(BHspline, 0);
%             end
%             obj.fitDemagnetizationSpline(materialStruct.BH(:,1), materialStruct.BH(:,2), materialStruct.H_c);
%             loadFEMMmaterial@MAT_Magnetic(obj, femmName);
%         end
% 
%         function fitDemagnetizationSpline(obj, Bvals, Hvals, Hc)
%             arguments
%                 obj 
%                 Bvals (1,:) double; 
%                 Hvals (1,:) double;
%                 Hc (1,1) double;
%             end
%             obj.Hc = Hc;
%             if obj.IsLinearMAG == true
%                 obj.Br = obj.Hc*(obj.Mu0*obj.RelativePermeability);
%             else
%                 % make symmetric and shift by HC
%                 BvalsSymm = [flip(-Bvals(1, 2:end), 2), Bvals];
%                 HvalsSymm = [flip(-Hvals(1, 2:end), 2), Hvals] - obj.Hc;
%                 % set recoil permeability to slope at (0, Br)
%                 HBsplineFull = pchip(HvalsSymm, BvalsSymm);
%                 MuRecoil = ppval(fnder(HBsplineFull), 0);
%                 obj.Br = ppval(HBsplineFull, 0);
%                 % extend with air permeability to extrapolate conservatively
%                 deltaH = obj.Hc/5;
%                 deltaB = MuRecoil*deltaH;
%                 Bvals = [BvalsSymm(1) - deltaB*(1:3), BvalsSymm, BvalsSymm(end) + deltaB*(1:3)];
%                 Hvals = [HvalsSymm(1) - deltaH*(1:3), HvalsSymm, HvalsSymm(end) + deltaH*(1:3)];
%                 DemagValues = min(1 - (Bvals - MuRecoil.*Hvals)/obj.Br, 1);
%                 obj.DemagBspline = pchip(Bvals, DemagValues);
%                 obj.DemagBsplineDer = fnder(obj.DemagBspline);
%             end
%         end
% 
%         function D = getDemagnetization(obj, Bx, By, x, y)
%             if obj.IsLinearMAG
%                 D = zeros(size(x));
%             else
%                 angle = obj.Angle(x,y);
%                 B_norm = Bx.*cos(angle) + By.*sin(angle);
%                 D = ppval(obj.DemagBspline, B_norm);
%             end
%         end
% 
%         % overwrite to extend to extrapolate to both sides
%         % function fitHBspline(obj, extendBH)
%         %     arguments
%         %         obj 
%         %         extendBH (1,1) logical = true;
%         %     end
%         %     % extend B and H manually by three linear points for smooth extrapolation of vacuum permeability
%         %     if extendBH
%         %         deltaH = obj.Hvalues(end) - obj.Hvalues(1);
%         %         deltaB = obj.Mu0*deltaH;
%         %         obj.Hvalues = [obj.Hvalues(1) - deltaH*(1:3), obj.Hvalues, obj.Hvalues(end) + deltaH*(1:3)];
%         %         obj.Bvalues = [obj.Bvalues(1) - deltaB*(1:3), obj.Bvalues, obj.Bvalues(end) + deltaB*(1:3)];
%         %     end
%         %     obj.HBspline = pchip(obj.Bvalues, obj.Hvalues);
%         %     obj.HBsplineDer = fnder(obj.HBspline);
%         %     obj.HBsplineDer2 = fnder(obj.HBsplineDer);
%         %     obj.HBsplineInt = fnint(obj.HBspline);
%         % 
%         %     obj.HBsplineNonshift = pchip(obj.Bvalues, obj.Hvalues + obj.Hc);
%         %     obj.HBsplineNonshiftDer = fnder(obj.HBsplineNonshift);
%         % end
% 
%         function setCoercivity(obj, Hc)
%             obj.Hc = Hc;
%         end
% 
%         function [Bx, By] = getRemanence(obj, x, y)
%             Bx = cos(obj.Angle(x,y))*obj.Br;
%             By = sin(obj.Angle(x,y))*obj.Br;
%         end
% 
%         function [Hx, Hy] = getMagneticFieldStrength(obj, Bx, By, x, y)
%             alpha = obj.Angle(x,y);
%             nu = obj.getReluctivity(sqrt(Bx.^2 + By.^2));
%             Hx =  nu.*Bx - cos(alpha).*obj.Hc;
%             Hy =  nu.*By - sin(alpha).*obj.Hc;
%         end
% 
%         function E = getEnergyDensity(obj, Bx, By, x, y)
%             alpha = obj.Angle(x,y);
%             % rotation in reference system
%             Balpha = Bx.*cos(alpha) + By.*sin(alpha);
%             Bbeta = -Bx.*sin(alpha) + By.*cos(alpha);
% 
%             % linear for now
%             Brem = obj.Br;
% 
%             B = (Bx.^2+By.^2).^0.5;
%             nu = obj.getReluctivity(B); 
%             % int(B.dH) from Br to Balpha. see https://www.femm.info/wiki/PMEnergy#ref3
%             E = 0.5.*nu.*(Balpha - Brem).^2 + 0.5.*nu.*Bbeta.^2; 
%         end
% 
%         function C = getCoenergyDensity(obj, Bx, By, x, y)
%             alpha = obj.Angle(x,y);
%             % rotation in reference system
%             Balpha = Bx.*cos(alpha) + By.*sin(alpha);
%             Bbeta = -Bx.*sin(alpha) + By.*cos(alpha);
% 
%             % linear for now
%             B = (Bx.^2+By.^2).^0.5;
%             nu = obj.getReluctivity(B); 
%             % int(H.dB) from -Hc to H. see https://www.femm.info/wiki/PMEnergy#ref3
%             C = 0.5.*nu.*Balpha.^2 + 0.5.*nu.*Bbeta.^2; 
%         end
% 
% 
%         function plotBH(obj)
%             if ~isempty(obj.Bvalues)
%                 Bmax = max(obj.Bvalues)*2.1;
%             else
%                 Bmax = obj.Br*1.1;
%             end
%             B = -Bmax:0.001:Bmax;
%             if obj.IsLinearMAG
%                 H = (B-obj.Br)./(obj.RelativePermeability*obj.Mu0);
%             else
%                 H = ppval(obj.HBspline, B);
%             end
%             % B-H curve
%             plot(H, B, "Color", "black", LineWidth=1.5)
%             if ~isempty(obj.Bvalues)
%                 hold on
%                 scatter(obj.Hvalues, obj.Bvalues, "filled", "MarkerEdgeColor","black", "Marker","x","LineWidth",2)
%             end
%             grid on
%             xlabel("H (A/m)")
%             ylabel("B (T)")
%             title("B-H-curve")
%         end
% 
%         function plotCharacteristics(obj)
%             figure("Name", "Material Characteristics");
%             obj.plotBH();
%         end
%     end
% end