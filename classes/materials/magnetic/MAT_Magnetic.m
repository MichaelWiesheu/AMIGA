% MAT_Magnetic: equation element for magnetoquasistatic magnetic simulations
%
%   material = MAT_Magnetic(region, regionNumbers, args);
%
% INPUT:
%
%   region:          object holding FE spaces and meshes (IGA_Region or FEM_Region)
%   regionNumbers:   array holding the region numbers that the material is set to
%   args:            additional arguments that define the material
%
% OUTPUT:
%
%   obj:    MAT_Magnetic
%
% Copyright (C) 2026 Michael Wiesheu
%
%    This program is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.

%    This program is distributed in the hope that it will be useful, 
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with this program.  If not, see <http://www.gnu.org/licenses/>.

classdef MAT_Magnetic < MAT
    properties
        RelativePermeability;               % [-]
        Conductivity;                       % [S/m]
        IsLaminatedZ;                       % [true/false]
        LaminationThickness;                % [m]
        Remanence;                          % [T]               Permanent magnet properties
        Coercivity;                         % [A/m]             Permanent magnet properties
        MagnetizationDirection;             % [rad]             Function @f(x, y) for possible magnetization
        Bvalues, Hvalues;                   %                   Nonlinear material measurement points
    end
    properties(Hidden)
        Mu0 = 4*pi*1e-7;                    % [H/m]
        FastRHSassembly = true;             % [true/false]      Determine if Knonlin is explicicely built (false) or as Knonlin*a at the RHS (true)
        HofBspline, HofBsplineDer;          %                   Preevaluated BH-Spline and derivatives
        HofBsplineDer2, HofBsplineInt;      %                   Preevaluated BH-Spline and derivatives
        BofHspline, BofHsplineInt;          %                   Preevaluated BH-Spline and derivatives
        DemagBspline, DemagBsplineDer;      %                   Permanent magnet properties
        CurrentPostprocessing;              %                   Current density for plotting
    end

    methods (Access = public)
        function obj = MAT_Magnetic(region, regionNumbers, args)
            arguments
                region {mustBeA(region, {'IGA_RegionMagnetic', 'FEM_RegionMagnetic'})};
                regionNumbers;
                args.CostPerKG = 0;
                args.Density = 0;
                args.FillFactor = 1;
                args.IsLinear (1, 1) logical = true;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7, 0.7, 0.7];
                % magnetic attributes
                args.FEMMname = [];
                args.RelativePermeability = 1;
                args.Conductivity = 0;
                args.LaminationThickness = 0;
                args.Remanence = 0;
                args.Coercivity = 0;
                args.MagnetizationDirection = 0;
            end
            obj@MAT(region, regionNumbers, "CostPerKG", args.CostPerKG , "Density", args.Density, "FillFactor", args.FillFactor, ...
                "IsLinear", args.IsLinear, "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor);

            obj.setRelativePermeability(args.RelativePermeability);
            obj.setConductivity(args.Conductivity);
            obj.setLaminationThickness(args.LaminationThickness);
            obj.setMagnetizationDirection(args.MagnetizationDirection);
            if obj.IsLinear
                obj.setLinearMagnetProperties(args.Remanence, args.Coercivity);   
            end
            if ~isempty(args.FEMMname)
                obj.loadFEMMmaterial(args.FEMMname);
            end
            obj.resetCurrentPostprocessing();
        end

        function setRelativePermeability(obj, mur)
            obj.RelativePermeability = mur;
        end

        function mur = getRelativePermeability(obj)
            mur = obj.RelativePermeability;
        end

        function setConductivity(obj, sigma)
            obj.Conductivity = sigma;
        end

        function sigma = getConductivity(obj)
            sigma = obj.Conductivity;
        end

        function setMagnetizationDirection(obj, angle)
            if isnumeric(angle)
                obj.MagnetizationDirection = @(x, y) ones(size(x))*angle;
            elseif isa(angle, 'function_handle') && nargin(angle) == 2
                obj.MagnetizationDirection = angle;
            else
                error('MAT_Magnetic:The magnetization direction must be either a scalar or a function depending on x and y');
            end
        end

        function setLinearMagnetProperties(obj, Br, Hc)
            mu = obj.getPermeability(0);
            if Br ~= 0 && Hc ~= 0
                assert(abs(Br- mu*Hc) < 1e-10, 'You specified contradicting Remanence, Coercivity and Relative Permeability');
            elseif Br ~=0
                Hc = Br/mu;
            elseif Hc ~=0
                Br = mu*Hc;
            end
            obj.setRemanence(Br);
            obj.setCoercivity(Hc); 
        end

        function setRemanence(obj, Br)
            obj.Remanence = Br;
        end

        function [Bx, By] = getRemanence(obj, x, y)
            arguments
                obj
                x = 0;
                y = 0;
            end
            Bx = cos(obj.MagnetizationDirection(x, y))*obj.Remanence;
            By = sin(obj.MagnetizationDirection(x, y))*obj.Remanence;
        end

        function setCoercivity(obj, Hc)
            obj.Coercivity = Hc;
        end

        function [Hcx, Hcy] = getCoercivity(obj, x, y)
            arguments
                obj
                x = 0;
                y = 0;
            end
            Hcx = cos(obj.MagnetizationDirection(x, y))*obj.Coercivity;
            Hcy = sin(obj.MagnetizationDirection(x, y))*obj.Coercivity;
        end

        function [Hx, Hy] = getMagneticFieldStrength(obj, Bx, By, x, y)
            alpha = obj.MagnetizationDirection(x, y);
            nu = obj.getReluctivity(sqrt(Bx.^2 + By.^2));
            Hx =  nu.*Bx - cos(alpha).*obj.Coercivity;
            Hy =  nu.*By - sin(alpha).*obj.Coercivity;
        end

        function setLaminationThickness(obj, d)
            obj.LaminationThickness = d;
            obj.IsLaminatedZ = d>0;
            if obj.FillFactor == 1 && obj.LaminationThickness > 0
                warning('MAT_Magnetic: You set a lamination thickness but the fill factor is 1.');
            end
        end

        function d = getLaminationThickness(obj)
            d = obj.LaminationThickness;
        end

        function mu = getPermeability(obj, B)
            arguments
                obj
                B = 0;
            end
            if obj.IsLinear
                mu = obj.RelativePermeability*obj.Mu0*ones(size(B));
            else
                B(B<=1e-8) = 1e-8; % avoid zero division
                mu = B./ppval(obj.HofBspline, B);
                % correct B values higher than measurement (assume behavior like vacuum)
                Hmax = ppval(obj.HofBspline, obj.Bvalues(end));
                mu(B>obj.Bvalues(end)) = B(B>obj.Bvalues(end))./((B(B>obj.Bvalues(end))-obj.Bvalues(end))./obj.Mu0 + Hmax);
            end
        end

        function nu = getReluctivity(obj, B)
            arguments
                obj
                B = 0;
            end
            if obj.IsLinear
                nu = 1/(obj.RelativePermeability*obj.Mu0)*ones(size(B));
            else
                nu = 1./obj.getPermeability(B);
            end
        end

        function nuPrime = getNuPrime(obj, B)
            if obj.IsLinear
                nuPrime = zeros(size(B));
            else
                B(B<=1e-8) = 1e-8; % avoid zero division
                nuPrime = (ppval(obj.HofBsplineDer, B).*B - ppval(obj.HofBspline, B))./(B.^2);
                % correct B values higher than measurement (assume behavior like vacuum)
                B2correct = B(B>obj.Bvalues(end));
                nuPrime(B>obj.Bvalues(end)) = (obj.Bvalues(end)-obj.Mu0*obj.Hvalues(end))/obj.Mu0./B2correct.^2;
            end
        end

        function d2nudB2 = getd2nudB2(obj, B)
            if obj.IsLinear
                d2nudB2 = zeros(size(B));
            else
                B(B<=1e-8) = 1e-8; % avoid zero division
                d2nudB2 = (ppval(obj.HofBsplineDer2, B).*B.^2 - 2* ppval(obj.HofBsplineDer, B).*B  + 2*ppval(obj.HofBspline, B))./(B.^3);
                B2correct = B(B>obj.Bvalues(end));
                d2nudB2(B>obj.Bvalues(end)) = -2*(obj.Bvalues(end)-obj.Mu0*obj.Hvalues(end))/obj.Mu0./B2correct.^3;
            end
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%% Matrix definitions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.Space.ndof, obj.Space.ndof);
            if nargout == 2
                if obj.IsLaminatedZ
                    coeff = 1/12*obj.getConductivity()*obj.LaminationThickness^2;
                    Mlin = obj.Mesh.length*int_gradu_gradv(obj.Space, obj.Space, obj.Mesh, coeff);
                else
                    Mlin = obj.Mesh.length*int_u_v(obj.Space, obj.Space, obj.Mesh, obj.getConductivity());
                end
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.Space.ndof, obj.Space.ndof);
            if ~obj.IsLinear && ~obj.FastRHSassembly
                Knonlin = obj.Mesh.length*int_gradu_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
            end

            if nargout == 2
                if obj.IsLinear
                    nu = obj.getReluctivity();
                    Klin = obj.Mesh.length*int_gradu_gradv(obj.Space, obj.Space, obj.Mesh, nu);
                else
                    Klin = sparse(obj.Space.ndof, obj.Space.ndof);
                end
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = zeros(obj.Space.ndof, 1);
            if obj.FastRHSassembly && ~obj.IsLinear
                Fnonlin = obj.Mesh.length*int_gradu_u_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
            end

            Flin = zeros(obj.Space.ndof, 1);
            if obj.Coercivity ~=0 && nargout == 2
                Flin = - obj.Mesh.length*int_gradv_Hc_bot(obj.Space, obj.Mesh, obj);
            end
            
            for iExc = 1:numel(obj.Excitations)
                Exc = obj.Excitations(iExc).Excitation;
                if nargout == 2
                    [Fnonlin_exc, Flin_exc] = Exc.getEXCvalues(t);
                    Fnonlin(Exc.LocalIndices) = Fnonlin(Exc.LocalIndices) + Fnonlin_exc;
                    Flin(Exc.LocalIndices) = Flin(Exc.LocalIndices) + Flin_exc;
                else
                    Fnonlin_exc = Exc.getEXCvalues(t);
                    Fnonlin(Exc.LocalIndices) = Fnonlin(Exc.LocalIndices) + Fnonlin_exc;
                end
            end
        end

        function J = JacobianMatrix(obj, t, y)
            if obj.IsLinear
                J = sparse(obj.Space.ndof, obj.Space.ndof);
            else
                if obj.FastRHSassembly
                    J = obj.Mesh.length*int_d_du_gradu_u_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
                else
                    J = obj.Mesh.length*int_del_delu_gradu_u_nu_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
                end
            end
        end

        function postprocess(obj, ts, y, yprime)
            obj.Solution.Time = ts;
            obj.Solution.Values = y;
            obj.Solution.ValuesDer = yprime;
            
            % automatic postprocessing for energy/losses only for small problems
            if numel(y) < 1e7 
                if obj.IsLaminatedZ
                    coeff = 1/12*obj.getConductivity()*obj.LaminationThickness^2;
                    obj.Solution.PowerLoss = - int_coeff_Bdot2(obj.Space, obj.Mesh, yprime, coeff, "length", obj.Region.Length);
                elseif obj.getConductivity() > 0 && isempty(obj.CurrentPostprocessing) 
                    % if conductor coupled -> extrenal evaluation
                    % assumption: WHOLE region is connected to conductor, else missing contributions to power loss
                    obj.Solution.PowerLoss = - int_sigma_E2(obj.Space, obj.Mesh, yprime, obj.getConductivity(), "length", obj.Region.Length);
                else
                    obj.Solution.PowerLoss = zeros(size(ts));
                end
                obj.Solution.Energy = int_energy_mag(obj.Space, obj.Mesh, y, obj, "length", obj.Region.Length);
                obj.Solution.EnergyLoss = sum(obj.Solution.PowerLoss.*gradient(ts));
            end
        end

        function resetCurrentPostprocessing(obj)
            obj.CurrentPostprocessing = struct('Element', {}, 'Regions', {});
        end

        function addCurrentPostprocessing(obj, el, regions)
            obj.CurrentPostprocessing(end+1).Element = el;
            obj.CurrentPostprocessing(end).Regions = regions;
        end

        function loadFEMMmaterial(obj, femmName)
            obj.Name = femmName;
            materialStruct = parseFEMMmagnetic(femmName);
            if isempty(materialStruct)
                error('MAT_Magnetic: FEMM Material %s not found. Check matlib.dat for your material', femmName);
            end
            if numel(materialStruct) > 1
                warning('MAT_Magnetic: Multiple FEMM entries for %s found, taking first one', femmName);
                materialStruct = materialStruct(1);
            end
            obj.setConductivity(materialStruct.Sigma*1e6);
            obj.setRelativePermeability(materialStruct.Mu_x);
            obj.setCoercivity(materialStruct.H_c);
            obj.setLinear(isempty(materialStruct.BH));
            obj.setFillFactor(materialStruct.LamFill);
            obj.setLaminationThickness(materialStruct.d_lam*1e-3);

            if obj.IsLinear
                obj.Remanence = obj.Coercivity*(obj.Mu0*obj.RelativePermeability);
            else
                obj.loadBHdata(materialStruct.BH(:, 1), materialStruct.BH(:, 2));
                BHsplineTemp = pchip(obj.Hvalues, obj.Bvalues);
                obj.Remanence = ppval(BHsplineTemp, obj.Coercivity);
            end
            if obj.Coercivity ~= 0
                obj.fitDemagnetizationCurve();
            end
        end

        function loadBHdata(obj, Bs, Hs, extendBH)
            arguments
                obj
                Bs (1, :) double;                    % [A/m]
                Hs (1, :) double;                    % [T]
                extendBH (1, 1) logical = true;      % [true/false] add three more points extrapolated with mu0
            end
            % extend B and H manually by three linear points for smooth extrapolation of vacuum permeability
            if extendBH
                deltaH = Hs(end) - Hs(1);
                deltaB = obj.Mu0*deltaH;
                Hs = [Hs, Hs(end) + deltaH*(1:3)];
                Bs = [Bs, Bs(end) + deltaB*(1:3)];
            end
            obj.Hvalues = Hs;
            obj.Bvalues = Bs;
            obj.setLinear(false);
            obj.fitHBdata();
        end

        function fitHBdata(obj)
            % Reverse fitting for nonlinear Iron
            BHsplineMassive = pchip(obj.Hvalues, obj.Bvalues);
            % Adjusted B-values considering air-like lamination
            BvaluesEffective = obj.FillFactor*ppval(BHsplineMassive, obj.Hvalues) + (1-obj.FillFactor)*obj.Mu0*obj.Hvalues;

            obj.HofBspline = pchip(BvaluesEffective, obj.Hvalues);
            obj.HofBsplineDer = fnder(obj.HofBspline);
            obj.HofBsplineDer2 = fnder(obj.HofBsplineDer);
            obj.HofBsplineInt = fnint(obj.HofBspline);
            obj.BofHspline = pchip(obj.Hvalues, BvaluesEffective);
            obj.BofHsplineInt = fnint(obj.BofHspline);
        end

        function fitDemagnetizationCurve(obj)
            % make symmetric and shift by HC
            BvalsSymm = [flip(-obj.Bvalues(1, 2:end), 2), obj.Bvalues];
            HvalsSymm = [flip(-obj.Hvalues(1, 2:end), 2), obj.Hvalues] - obj.Coercivity;
            % set recoil permeability to slope at (0, Br)
            HBsplineFull = pchip(HvalsSymm, BvalsSymm);
            MuRecoil = ppval(fnder(HBsplineFull), 0);
            % extend with air permeability to extrapolate conservatively
            deltaH = obj.Coercivity/5;
            deltaB = MuRecoil*deltaH;
            Bvals = [BvalsSymm(1) - deltaB*(1:3), BvalsSymm, BvalsSymm(end) + deltaB*(1:3)];
            Hvals = [HvalsSymm(1) - deltaH*(1:3), HvalsSymm, HvalsSymm(end) + deltaH*(1:3)];
            DemagValues = min(1 - (Bvals - MuRecoil.*Hvals)/obj.Remanence, 1);
            obj.DemagBspline = pchip(Bvals, DemagValues);
            obj.DemagBsplineDer = fnder(obj.DemagBspline);
        end

        function E = getEnergyDensity(obj, Bx, By, x, y)
            alpha = obj.MagnetizationDirection(x, y);
            B = (Bx.^2 + By.^2).^0.5;
            Bpar = Bx.*cos(alpha) + By.*sin(alpha);
            % Bbot = -Bx.*sin(alpha) + By.*cos(alpha);
            if obj.IsLinear
                nu = obj.getReluctivity(B); 
                E = 0.5.*nu.*(B.^2-obj.Remanence.^2) - obj.Coercivity.*(Bpar - obj.Remanence);
            else
                E = ppval(obj.HofBsplineInt, B) - ppval(obj.HofBsplineInt, obj.Remanence) - obj.Coercivity.*(Bpar - obj.Remanence);
            end
        end

        function C = getCoenergyDensity(obj, Bx, By, x, y)
            alpha = obj.MagnetizationDirection(x, y);
            B = (Bx.^2 + By.^2).^0.5;
            Bpar = Bx.*cos(alpha) + By.*sin(alpha);
            % Bbot = -Bx.*sin(alpha) + By.*cos(alpha);
            if obj.IsLinear
                nu = obj.getReluctivity(B); 
                % TBD FORMULA COENERGY WITH MAGNETS
                C = 0.5.*nu.*(B.^2-obj.Remanence.^2) - obj.Coercivity.*(Bpar - obj.Remanence);
            else
                % TBD FORMULA COENERGY WITH MAGNETS or at least nonlinear without magnets
                C = ppval(obj.HofBsplineInt, B) - ppval(obj.HofBsplineInt, obj.Remanence) - obj.Coercivity.*(Bpar - obj.Remanence);
            end
        end

        function D = getDemagnetization(obj, Bx, By, x, y)
            if obj.IsLinear || obj.Coercivity == 0
                D = zeros(size(x));
            else
                angle = obj.MagnetizationDirection(x, y);
                B_norm = Bx.*cos(angle) + By.*sin(angle);
                D = ppval(obj.DemagBspline, B_norm);
            end
        end

        function Jz = getCurrentDensity(obj, t, AzPrime, reg, x, y)
            % default: plain massive solid
            if obj.IsLaminatedZ || obj.getConductivity() == 0
                Jz = zeros(size(x));
            else
                Jz = -obj.Conductivity.*AzPrime;
            end
            % in case of current density / stranded / solid conductor: overwrite
            for iEl = 1:numel(obj.CurrentPostprocessing)
                el = obj.CurrentPostprocessing(iEl).Element;
                if ismember(reg, obj.CurrentPostprocessing(iEl).Regions)
                    Jz = el.getCurrentDensity(t, x, y, AzPrime, reg);
                end
            end
        end

        function Jz = getLossDensity(obj, t, AzPrime, Bdot, reg, x, y)
            if obj.getConductivity() == 0
                Jz = zeros(size(x));
            elseif obj.IsLaminatedZ
                % laminated case
                d = obj.LaminationThickness;
                Jz = 1/12*obj.getConductivity()*d^2.*Bdot.^2;
            else
                % massive solid
                Jz = obj.Conductivity.*AzPrime.^2;
            end
            % in case of current density / stranded / solid conductor: overwrite
            for iEl = 1:numel(obj.CurrentPostprocessing)
                el = obj.CurrentPostprocessing(iEl).Element;
                if ismember(reg, obj.CurrentPostprocessing(iEl).Regions)
                    Jz = el.getLossDensity(t, x, y, AzPrime, reg);
                end
            end
        end

        

        function plotCharacteristics(obj)
            figure("Name", "Material Characteristics");
            % B-H curve
            subplot(2, 2, 1)
            obj.plotBH();
            % B-mu-curve
            subplot(2, 2, 2)
            obj.plotBMu();
            % B-nu-curve
            subplot(2, 2, 3)
            obj.plotBNu();
            % B-nuprime-curve
            subplot(2, 2, 4)
            obj.plotBNuPrime();
        end

        function plotBH(obj)
            if ~isempty(obj.Bvalues)
                Bmax = max(obj.Bvalues)*1.1;
            else
                Bmax = 1;
            end
            B = -Bmax:0.001:Bmax;
            H = obj.getMagneticFieldStrength(B, zeros(size(B)), zeros(size(B)), zeros(size(B)));
            % B-H curve
            plot(H, B, "Color", "black", LineWidth=1.5)
            if ~isempty(obj.Bvalues)
                hold on
                scatter(obj.Hvalues, obj.Bvalues, "filled", "MarkerEdgeColor", "black", "Marker", "x", "LineWidth", 2)
            end
            grid on
            xlabel("H (A/m)")
            ylabel("B (T)")
            title("B-H-curve")
        end

        function plotBMu(obj)
            b = 0:0.001:max(obj.Bvalues)*1.1;
            mur = obj.getPermeability(b)/obj.Mu0;
            plot(b, mur, "Color", "black", LineWidth=1.5)
            hold on
            scatter(obj.Bvalues, obj.Bvalues./obj.Hvalues/obj.Mu0, "filled", "MarkerEdgeColor", "black", "Marker", "x", "LineWidth", 2)
            grid on
            xlabel("B (T)")
            ylabel("Mu_r")
            title("B-mu-curve")
        end

        function plotBNu(obj)
            b = 0:0.001:max(obj.Bvalues)*1.1;
            nu = obj.getReluctivity(b);
            plot(b, nu, "Color", "black", LineWidth=1.5)
            hold on
            scatter(obj.Bvalues, obj.Hvalues./obj.Bvalues, "filled", "MarkerEdgeColor", "black", "Marker", "x", "LineWidth", 2)
            grid on
            xlabel("B (T)")
            ylabel("Nu ")
            title("B-nu-curve")
        end

        function plotBNuPrime(obj)
            b = 0:0.001:max(obj.Bvalues)*1.1;
            nuP = obj.getNuPrime(b);
            plot(b, nuP, "Color", "black", LineWidth=1.5)
            grid on
            xlabel("B (T)")
            ylabel("dNu/dB ")
            title("B-nu'-curve")
        end
    end
end