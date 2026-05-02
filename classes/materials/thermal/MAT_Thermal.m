% MAT_Thermal: equation element for thermal heat transfer simulations
%
%   material = MAT_Thermal(region, regionNumbers, args);
%
% INPUT:
%
%   region:          object holding FE spaces and meshes (IGA_Region or FEM_Region)
%   regionNumbers:   array holding the region numbers that the material is set to
%   args:            additional arguments that define the material
%
% OUTPUT:
%
%   obj:    MAT_Thermal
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

classdef MAT_Thermal < MAT
    properties
        HeatCapacity;                       % [J/(m^3*K)]       Volumetric
        Conductivity;                       % [W/(m*K)]         Heat conductivity
        Tvalues, Kvalues;                   %                   Nonlinear material measurement points
    end
    properties(Hidden)
        FastRHSassembly = true;             % [true/false]      Determine if Knonlin is explicicely built (false) or as Knonlin*a at the RHS (true)
        KofTspline, KofTsplineDer;          %                   Preevaluated TK-Spline and derivatives
        KofTsplineDer2, KofTsplineInt;      %                   Preevaluated TK-Spline and derivatives
    end

    methods
        function obj = MAT_Thermal(region, regionNumbers, args)
            arguments
                region {mustBeA(region, {'IGA_RegionThermal', 'FEM_RegionThermal'})};
                regionNumbers;
                args.CostPerKG = 0;
                args.Density = 0;
                args.IsLinear (1, 1) logical = true;
                args.PlotAlpha = 1;
                args.PlotColor = [0.7,0.7,0.7];
                % additional attributes
                args.FEMMname = [];
                args.Conductivity = [];
                args.HeatCapacity = [];
            end
            obj@MAT(region, regionNumbers, "CostPerKG", args.CostPerKG, "Density", args.Density, ...
                "IsLinear", args.IsLinear, "PlotAlpha", args.PlotAlpha, "PlotColor", args.PlotColor);
            
            obj.setConductivity(args.Conductivity);
            obj.setHeatCapacity(args.HeatCapacity);
            if ~isempty(args.FEMMname)
                obj.loadFEMMmaterial(args.FEMMname);
            end
        end

        function cp = setHeatCapacity(obj, cp)
            obj.HeatCapacity = cp;
        end

        function cp = getHeatCapacity(obj)
            cp = obj.HeatCapacity;
        end

        function setConductivity(obj, kappa)
            obj.Conductivity = kappa;
        end
        
        function kappa = getConductivity(obj, T)
            arguments
                obj 
                T = 0;
            end
            if obj.IsLinear
                kappa = obj.Conductivity;
            else
                kappa = ppval(obj.KofTspline, T);
            end
        end

        function dkdT = getKappaPrime(obj, T)
            if obj.IsLinear
                dkdT = zeros(size(T));
            else
                dkdT = ppval(obj.KofTsplineDer, T);
            end
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.Space.ndof, obj.Space.ndof);
            if nargout == 2 
                Mlin = obj.Mesh.length*int_u_v(obj.Space, obj.Space, obj.Mesh, obj.getHeatCapacity());
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.Space.ndof, obj.Space.ndof);
            if ~obj.IsLinear && ~obj.FastRHSassembly
                Knonlin = obj.Mesh.length*int_gradu_kappa_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
            end

            if nargout == 2
                if obj.IsLinear
                    kappa = obj.getConductivity();
                    Klin = obj.Mesh.length*int_gradu_gradv(obj.Space, obj.Space, obj.Mesh, kappa);
                else
                    Klin = sparse(obj.Space.ndof, obj.Space.ndof);
                end
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = zeros(obj.Space.ndof, 1);
            if obj.FastRHSassembly && ~obj.IsLinear
                Fnonlin = obj.Mesh.length*int_gradu_u_kappa_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
            end
            Flin = zeros(obj.Space.ndof, 1);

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
                    J = obj.Mesh.length*int_d_du_gradu_u_kappa_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
                else
                    J = obj.Mesh.length*int_del_delu_gradu_u_kappa_gradv(obj.Space, obj.Space, obj.Mesh, y, obj);
                end
            end
        end

        function postprocess(obj, t, y, yprime)
            obj.Solution.Time = t;
            obj.Solution.Temperature = y;
            obj.Solution.TemperatureDer = yprime;
        end

        function loadFEMMmaterial(obj, femmName)
            obj.Name = femmName;
            materialStruct = parseFEMMthermal(femmName);
            if isempty(materialStruct)
                error('MAT_Thermal: FEMM Material %s not found. Check heatlib.dat for your material', femmName);
            end
            if numel(materialStruct) > 1
                warning('MAT_Thermal: Multiple FEMM entries for %s found, taking first one', femmName);
                materialStruct = materialStruct(1);
            end
            obj.setConductivity(materialStruct.Kx);
            obj.setHeatCapacity(materialStruct.Kt*1e6);
            obj.setLinear(isempty(materialStruct.TK));

            if ~obj.IsLinear
                obj.loadTKdata(materialStruct.TK(:,1), materialStruct.TK(:,2));
            end
        end

        function loadTKdata(obj, Ts, Ks)
            arguments
                obj
                Ts (1, :) double;                    % [K]          temperature array
                Ks (1, :) double;                    % [W/(m*K)]    conductivity array
            end
            obj.Tvalues = Ts;
            obj.Kvalues = Ks;
            obj.setLinear(false);
            obj.fitTKdata();
        end

        function fitTKdata(obj)
            obj.KofTspline = pchip(obj.Tvalues, obj.Kvalues);
            obj.KofTsplineDer = fnder(obj.KofTspline);
            obj.KofTsplineDer2 = fnder(obj.KofTsplineDer);
            obj.KofTsplineInt = fnint(obj.KofTspline);
        end

        function plotTK(obj)
            if ~isempty(obj.Tvalues)
                Tmax = max(obj.Tvalues)*1.1;
            else
                Tmax = 1000;
            end
            T =0:Tmax;
            Kappa = obj.getConductivity(T);
            figure
            plot(T, Kappa, "Color", "black", LineWidth=1.5)
            if ~isempty(obj.Tvalues)
                hold on
                scatter(obj.Tvalues, obj.Kvalues, "filled", "MarkerEdgeColor", "black", "Marker", "x", "LineWidth", 2)
            end
            grid on
            xlabel("T (K)")
            ylabel("Kappa (W/(m*K))")
            title("T-Conductivity-curve")
        end
    end
end