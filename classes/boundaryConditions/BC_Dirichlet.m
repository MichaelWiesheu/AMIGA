% BC_Dirichlet: general BC class for fixed (dirichlet) boundary conditions in strong form u = Value
%
% INPUT:
%
%   parentElement:          any equation element that provides DOFs 
%   boundaryDOFs:           the DOF numbers of the boundary
%   
%   args.Value:             optional value, default is homogeneous zero condition
%   args.ValueDerivative:   optional value for changing conditions in the time domain
%
% OUTPUT:
%
%   obj:    BC_Dirichlet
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


classdef BC_Dirichlet < BC
    properties (Access = public)
        Value
        ValueDerivative
    end

    methods (Access = public)
        function obj = BC_Dirichlet(parentElement, boundaryDOFs, args)
            arguments
                parentElement 
                boundaryDOFs 
                args.Value = 0;
                args.DerValue = 0;
            end
            obj@BC(parentElement, boundaryDOFs);
            obj.RemoveDOFs = obj.BoundaryDOFs;
            obj.KeepDOFs = setdiff(1:parentElement.NumberDOF, obj.RemoveDOFs);

            obj.Name = "Dirichlet";
            obj.ValueDerivative = args.DerValue;
            obj.Value = args.Value;

            obj.CK = sparse(numel(obj.RemoveDOFs), numel(obj.KeepDOFs));
            obj.CR = sparse(eye(numel(obj.RemoveDOFs)));
        end

        function [b, db] = getBCvalues(obj, t)
            if isa(obj.Value, "function_handle")
                b = ones(numel(obj.RemoveDOFs), 1) * obj.Value(t);
            else
                b = ones(numel(obj.RemoveDOFs), 1) * obj.Value;
            end

            if isa(obj.ValueDerivative, "function_handle")
                db = ones(numel(obj.RemoveDOFs), 1) * obj.ValueDerivative(t);
            else
                db = ones(numel(obj.RemoveDOFs), 1) * obj.ValueDerivative;
            end
        end
    end
end