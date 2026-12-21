% EXC: general excitation that integrates the function set by .setValue() 
%      which is then included as a contribution in the material. 
%      In the strong form it would be the right-hand-side of the equation
%
% INPUT:
%
%   material:            MAT element (e.g. MAT_Magnetic, MAT_Thermal)
%   regionNumbers:       optional argument if only certain region numbers of the material are affected
%
%
% OUTPUT:
%
%   obj:    EXC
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


classdef EXC < handle
    properties (Access = public)
        Name;
        ParentRegion;
        ParentMaterial;
        RegionNumbers;
        LocalIndices;
        Space, Mesh;
        ExcitationFunction;
        IsTimeDependent = false;
        IsSpaceDependent = false;
        RHS;                            % generic vector for constant excitations
    end


    methods (Access = public)
        function obj = EXC(material, regionNumbers)
            arguments
                material MAT
                regionNumbers = material.RegionNumbers;
            end
            assert(all(ismember(regionNumbers, material.RegionNumbers)), "You are setting the excitation for a region, which is not defined for the given material!");
            if isempty(obj.ParentMaterial) 
                obj.ParentMaterial = material;
                obj.ParentRegion = material.Region;
                obj.RegionNumbers = regionNumbers;
                [obj.Mesh, obj.Space, obj.LocalIndices] = material.extractMeshSpace(regionNumbers);
                material.addExcitation(obj);
            end
        end
        
        % possible inputs:
        % valueOrFunction = value
        % valueOrFunction = @(t) value(t)
        % valueOrFunction = @(x,y) value(x,y)
        % valueOrFunction = @(t) @(x,y) value(t,x,y)
        function setValue(obj, valueOrFunction)
            % check input
            if isa(valueOrFunction, "function_handle")
                if nargin(valueOrFunction) == 1
                    obj.IsTimeDependent = true;
                    spaceFunction = valueOrFunction(0);
                    if isa(spaceFunction, "function_handle")
                        assert(nargin(spaceFunction) == 2, "function structure must be @(t) @(x,y) ...");
                        obj.IsSpaceDependent = true;
                    else
                        obj.IsSpaceDependent = false;
                    end
                elseif nargin(valueOrFunction) == 2
                    obj.IsTimeDependent = false;
                    obj.IsSpaceDependent = true;
                end
            else
                obj.IsTimeDependent = false;
                obj.IsSpaceDependent = false;
            end

            obj.ExcitationFunction = valueOrFunction;
            obj.RHS = obj.Mesh.length*int_f_v(obj.Space, obj.Mesh, 1);
        end

        % negative values because of f is on lhs due to convention My_dot + Ky + f = 0
        function [Fnonlin, Flin] = getEXCvalues(obj, t)
            if obj.IsSpaceDependent && obj.IsTimeDependent
                valueOfT = obj.ExcitationFunction(t);
                Fnonlin = -obj.Mesh.length*int_f_v(obj.Space, obj.Mesh, valueOfT);
                if nargout == 2
                    Flin = zeros(obj.Space.ndof, 1);
                end
            elseif obj.IsSpaceDependent
                Fnonlin = zeros(obj.Space.ndof, 1);
                if nargout == 2
                    Flin = -obj.Mesh.length*int_f_v(obj.Space, obj.Mesh, obj.ExcitationFunction);
                end
            elseif obj.IsTimeDependent
                value = obj.ExcitationFunction(t);
                Fnonlin = -value*obj.RHS;
                if nargout == 2
                    Flin = zeros(obj.Space.ndof, 1);
                end
            else
                Fnonlin = zeros(obj.Space.ndof, 1);
                if nargout == 2
                    Flin = -obj.ExcitationFunction*obj.RHS;
                end
            end
        end
    end
end