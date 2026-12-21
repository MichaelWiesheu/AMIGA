% OPT_Element: abstract optimization element that extends the basic EQS_Element class by derivatives
%
% OUTPUT:
%
%   obj:    OPT_Element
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


classdef OPT_Element < handle
    properties (Access = public)
        OptimizationResponses, NumberOptimizationResponses;
        OptimizationParameters, NumberOptimizationParameters;
        SaveDirectory;
    end

    methods (Abstract)
        r = responses(obj, t, x, y)
        drdy = partial_r_partial_y(obj, t, x, y)
        drdx = partial_r_partial_x(obj, t, x, y)
        dedx = partial_e_partial_x(obj, t, x, y)
        optimizationUpdate(obj, x);
    end

    methods
        function obj = OPT_Element()
            obj.resetOptimizationResponses();
            obj.resetOptimizationParameters();
        end

         function addOptimizationParameter(obj, name, initVal, minVal, maxVal, args)
             arguments
                 obj 
                 name 
                 initVal 
                 minVal 
                 maxVal 
                 args.NameMap = name;
                 args.Index = 1;
             end
            pos = numel(obj.OptimizationParameters) + 1;
            if pos > 1
                assert(~any(name == vertcat(obj.OptimizationParameters.Name)), 'This parameter (%s) has already been added to the element!', name);
            end
            assert(minVal~=maxVal, "The minimum and maximum values must be different for parameters that may change!");
            obj.OptimizationParameters(pos).Name = name;
            obj.OptimizationParameters(pos).Init = initVal;
            obj.OptimizationParameters(pos).Min = minVal;
            obj.OptimizationParameters(pos).Max = maxVal;
            obj.OptimizationParameters(pos).NameMap = args.NameMap;
            obj.OptimizationParameters(pos).Index = args.Index;
            obj.NumberOptimizationParameters = obj.NumberOptimizationParameters + 1;
        end

        function addOptimizationResponse(obj, name)
            pos = numel(obj.OptimizationResponses) + 1;
            if pos > 1
                assert(~any(name == vertcat(obj.OptimizationResponses.Name)), "This response has already been added to the element!");
            end
            obj.OptimizationResponses(pos).Name = name;
            obj.NumberOptimizationResponses = obj.NumberOptimizationResponses + 1;
        end

        function resetOptimizationParameters(obj)
            obj.OptimizationParameters = struct('Name', {}, 'Init', {}, 'Min', {}, 'Max', {});
            obj.NumberOptimizationParameters = 0;
        end

        function resetOptimizationResponses(obj)
            obj.OptimizationResponses = struct('Name', {});
            obj.NumberOptimizationResponses = 0;
        end
    end
end