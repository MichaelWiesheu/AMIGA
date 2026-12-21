% OPT_Scenario: class that takes an OPT_System, which can be added to an OPT_Manager for multiobjective optimization
%
% OUTPUT:
%
%   obj:    OPT_Scenario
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


classdef  OPT_Scenario < handle
    properties
        Objectives;
        Constraints;
        Parameters;
        System;
        Type;
        Time;
        xsave1, rsave1;             % saved evaluation of responses
        xsave2, rsave2, gradrsave2; % saved evaluations of responses and gradients
        SaveDirectory;
        DoPlotFunction, DoOutputFunction;
        OptimizationHistory;
        StartTime;
    end

    methods
        function obj = OPT_Scenario(opt_system, type, args)
            arguments
                opt_system OPT_System
                type {mustBeMember(type, ["static"])}; % only static so far
                args.time = 0;
                args.DoPlotFunction (1,1) logical = false;
                args.DoOutputFunction (1,1) logical = true;
            end
            obj.System = opt_system;
            obj.Type = type;
            obj.Time = args.time;
            obj.DoPlotFunction = args.DoPlotFunction;
            obj.DoOutputFunction = args.DoOutputFunction;

            obj.resetObjectives();
            obj.resetConstraints();

            obj.resetParameters();
        end

        function [f, gradf] = objective(obj, x_norm)
            % find design variables
            lowerBounds = obj.Parameters.Min(obj.Parameters.Type == "design");
            upperBounds = obj.Parameters.Max(obj.Parameters.Type == "design");

            % Rescale values from 0-1 to real values
            x_real = x_norm.*(upperBounds-lowerBounds) + lowerBounds;
            % Include fixed variables
            x = zeros(height(obj.Parameters), 1);
            x(obj.Parameters.Type == "design") = x_real;
            x(obj.Parameters.Type == "fixed") = obj.Parameters.Init(obj.Parameters.Type == "fixed");

            if nargout == 2
                % check if responses and derivatives have been evaluated recently
                if ~isempty(obj.xsave2) && all(obj.xsave2 == x)
                    r = obj.rsave2;
                    gradr = obj.gradrsave2;
                else
                    [r, gradr] = obj.System.response_function(x, obj.Time);
                    obj.xsave2 = x;
                    obj.rsave2 = r;
                    obj.gradrsave2 = gradr;
                end
            else
                % check if responses have been evaluated recently
                if ~isempty(obj.xsave1) && all(obj.xsave1 == x)
                    r = obj.rsave1;
                elseif ~isempty(obj.xsave2) && all(obj.xsave2 == x)
                    r = obj.rsave2;
                else
                    r = obj.System.response_function(x, obj.Time);
                    obj.xsave1 = x;
                    obj.rsave1 = r;
                end
            end
            % see which responses are objectives
            f = 0;
            gradf = zeros(height(obj.Parameters), 1);
            for iObjective = 1:height(obj.Objectives)
                ind_obj = obj.Objectives.Index(iObjective); 
                scale = obj.Objectives.Scaling(iObjective); 
                f = f + r(ind_obj)*scale;

                if nargout == 2
                    gradf = gradf + gradr(ind_obj, :)'*scale;
                end
            end
            % return only gradients of free design variables
            gradf = gradf(obj.Parameters.Type == "design");
            % rescale gradient of f because of parameter normalization
            gradf = gradf .* (upperBounds-lowerBounds);
        end

        function [c, ceq, gradc, gradceq] = constraints(obj, x_norm)
            if height(obj.Constraints) == 0
                c = []; ceq = []; gradc = []; gradceq = [];
                return
            end
            % find design variables
            lowerBounds = obj.Parameters.Min(obj.Parameters.Type == "design");
            upperBounds = obj.Parameters.Max(obj.Parameters.Type == "design");

            % Rescale values from 0-1 to real values
            x_real = x_norm.*(upperBounds-lowerBounds) + lowerBounds;
            % Include fixed variables
            x = zeros(height(obj.Parameters), 1);
            x(obj.Parameters.Type == "design") = x_real;
            x(obj.Parameters.Type == "fixed") = obj.Parameters.Init(obj.Parameters.Type == "fixed");

            if nargout > 2
                % check if responses and derivatives have been evaluated recently
                if ~isempty(obj.xsave2) && all(obj.xsave2 == x)
                    r = obj.rsave2;
                    gradr = obj.gradrsave2;
                else
                    [r, gradr] = obj.System.response_function(x, obj.Time);
                    obj.xsave2 = x;
                    obj.rsave2 = r;
                    obj.gradrsave2 = gradr;
                end
            else
                % check if responses have been evaluated recently
                if ~isempty(obj.xsave1) && all(obj.xsave1 == x)
                    r = obj.rsave1;
                elseif ~isempty(obj.xsave2) && all(obj.xsave2 == x)
                    r = obj.rsave2;
                else
                    r = obj.System.response_function(x, obj.Time);
                    obj.xsave1 = x;
                    obj.rsave1 = r;
                end
            end

            % Make values and derivatives for all constraints, do not distinguish inequality and equality
            allc = zeros(height(obj.Constraints), 1);
            allgradc = zeros(height(obj.Parameters), height(obj.Constraints));

            for iConstraint = 1:height(obj.Constraints)
                ind_constr = obj.Constraints.Index(iConstraint); 
                scale = obj.Constraints.Scaling(iConstraint);
                value = obj.Constraints.RefValue(iConstraint);
                type = obj.Constraints.Type(iConstraint);

                if type == "<" || type == "="
                    allc(iConstraint) = (r(ind_constr) - value)*scale;
                    if nargout > 2
                        allgradc(:, iConstraint) = gradr(ind_constr, :)*scale;
                    end
                else
                    allc(iConstraint) = -(r(ind_constr) - value)*scale;
                    if nargout > 2
                        allgradc(:, iConstraint) = -gradr(ind_constr, :)*scale;
                    end
                end
            end
            % return only gradients of free design variables
            allgradc = allgradc(obj.Parameters.Type == "design", :);
            % Rescale gradient of c because of parameter normalization
            allgradc = allgradc .* (upperBounds-lowerBounds);
            % get right indices for equality and inequality constraints
            ind_eq = find(obj.Constraints.Type == "=");
            ind_ineq = union(find(obj.Constraints.Type == ">"), ...
                             find(obj.Constraints.Type == "<"));
            c = allc(ind_ineq);
            ceq = allc(ind_eq);
            if nargout > 2
                gradc = allgradc(:, ind_ineq);
                gradceq = allgradc(:, ind_eq);
            end
        end
        
        function outputFunction(obj, x_design, optimValues, state)
            x = zeros(height(obj.Parameters), 1);
            x(obj.Parameters.Type == "design") = x_design;
            x(obj.Parameters.Type == "fixed") = obj.Parameters.Init(obj.Parameters.Type == "fixed");
            
            if ~isempty(obj.xsave1) && all(obj.xsave1 == x)
                r = obj.rsave1;
            elseif ~isempty(obj.xsave2) && all(obj.xsave2 == x)
                r = obj.rsave2;
            else
                r = obj.System.response_function(x);
                obj.xsave1 = x;
                obj.rsave1 = r;
            end
            % Store responses in Output struct
            pos = numel(obj.OptimizationHistory) + 1;
            obj.OptimizationHistory(pos).funccount = optimValues.funccount;
            obj.OptimizationHistory(pos).fval = optimValues.fval;
            obj.OptimizationHistory(pos).iteration = optimValues.iteration;
            obj.OptimizationHistory(pos).stepsize = optimValues.stepsize;
            obj.OptimizationHistory(pos).firstorderopt = optimValues.firstorderopt;
            obj.OptimizationHistory(pos).constrviolation = optimValues.constrviolation;
            obj.OptimizationHistory(pos).trustregionradius = optimValues.trustregionradius;
            obj.OptimizationHistory(pos).Responses = obj.System.OptimizationResponses;
            for iResponse = 1:obj.System.NumberOptimizationResponses
                obj.OptimizationHistory(pos).Responses(iResponse).Value = r(iResponse);
            end
            obj.OptimizationHistory(pos).Objectives = obj.System.OptimizationObjectives;
            for iObjective = 1:obj.System.NumberOptimizationObjectives
                ind_obj = vertcat(obj.System.OptimizationResponses.Name) == obj.System.OptimizationObjectives(iObjective).Name;
                obj.OptimizationHistory(pos).Objectives(iObjective).Value = r(ind_obj);
            end
            obj.OptimizationHistory(pos).Constraints = obj.System.OptimizationConstraints;
            for iConstraint = 1:obj.System.NumberOptimizationConstraints
                ind_constr = vertcat(obj.System.OptimizationResponses.Name) == obj.System.OptimizationConstraints(iConstraint).Name;
                obj.OptimizationHistory(pos).Constraints(iConstraint).Value = r(ind_constr);
            end
            obj.OptimizationHistory(pos).Parameters = obj.System.OptimizationParameters;
            for iParameter = 1:obj.System.NumberOptimizationParameters
                obj.OptimizationHistory(pos).Parameters(iParameter).Value = x(iParameter);
            end
            obj.OptimizationHistory(pos).TimeElapsed = toc(obj.StartTime);
            OptimizationHistory = obj.OptimizationHistory;
            save(obj.SaveDirectory + "/OptimizationHistory.mat", 'OptimizationHistory'); 

            if obj.DoOutputFunction
                obj.System.setOutputPaths(obj.SaveDirectory);
                obj.System.outputFunction(x, optimValues, state);
            end
        end

        function plotFunction(obj, x_design, optimValues, state)
            x = zeros(height(obj.Parameters), 1);
            x(obj.Parameters.Type == "design") = x_design;
            x(obj.Parameters.Type == "fixed") = obj.Parameters.Init(obj.Parameters.Type == "fixed");
            if obj.DoPlotFunction
                obj.System.setOutputPaths(obj.SaveDirectory);
                obj.System.plotFunction(x, optimValues, state);
            end
        end

        function generateFolders(obj, path)
            obj.SaveDirectory = path;
            mkdir(path)
            obj.System.setOutputPaths(path)
        end

        % Resetting
        function resetObjectives(obj)
            obj.Objectives = table('Size', [0 4], 'VariableNames', {'Name', 'NameMap', 'Scaling', 'Index'}, ...
                                                  'VariableTypes', {'string', 'string', 'double', 'double'});
        end
        
        function resetConstraints(obj)
            obj.Constraints = table('Size', [0 6], 'VariableNames', {'Name',  'NameMap', 'Type', 'RefValue', 'Scaling', 'Index'}, ...
                                                   'VariableTypes', {'string', 'string', 'string', 'double', 'double', 'double'});
        end

        function resetParameters(obj)
            obj.Parameters = table('Size', [0 7], 'VariableNames', {'Name', 'NameMap', 'Type', 'Index', 'Init', 'Min', 'Max'}, ...
                                                  'VariableTypes', {'string', 'string', 'string', 'double', 'double', 'double', 'double'});
            % initialize with parameters from system
            for iParam = 1:obj.System.NumberOptimizationParameters
                name = obj.System.OptimizationParameters(iParam).Name;
                value = obj.System.OptimizationParameters(iParam).Init;
                minValue = obj.System.OptimizationParameters(iParam).Min;
                maxValue = obj.System.OptimizationParameters(iParam).Max;
                obj.Parameters = [obj.Parameters; {name, name, 'design', iParam, value, minValue, maxValue}];
            end
        end

        function updateParameter(obj, name, args)
            arguments
                obj 
                name string; 
                args.UpdateName string = name;
                args.UpdateType {mustBeMember(args.UpdateType, ["design", "fixed"])} = "design"; % design = can freely change; fixed = not a design variable
                args.UpdateValue = [];
            end
            if args.UpdateName ~= name
                assert(~any(obj.Parameters.Name == args.UpdateName), 'Name %s is already in your parameters', args.UpdateName);
            end
            index = find(obj.Parameters.Name == name, 1);
            assert(~isempty(index), 'Parameter %s not in your optimization parameters!', name);
            obj.Parameters.Name(index) = args.UpdateName;
            obj.Parameters.Type(index) = args.UpdateType;
            if ~isempty(args.UpdateValue)
                obj.Parameters.Init(index) = args.UpdateValue;
            end
        end

        % objective will be always minimized! set scaling to -1 to maximize
        function addObjective(obj, name, args)
            arguments
                obj 
                name string;
                args.NameMap string = name;
                args.Scaling (1,1) double = 1;
            end
            assert(~any(obj.Objectives.Name == name), 'Objective %s already added!', name);
            index = findStructName(obj.System.OptimizationResponses, args.NameMap);
            assert(~isempty(index), 'Objective %s has not been defined as response in the system', args.NameMap);
            obj.Objectives = [obj.Objectives; {name, args.NameMap, args.Scaling, index}];
        end

        function addConstraint(obj, name, type, args)
            arguments
                obj 
                name string;
                type {mustBeMember(type, ["<", ">", "="])} = "<";
                args.NameMap string = name;
                args.RefValue (1,1) double = 0;
                args.Scaling (1,1) double = 1;
            end
            assert(~any(obj.Constraints.Name == name), 'Constraint %s already added!', name);
            index = findStructName(obj.System.OptimizationResponses, args.NameMap);
            assert(~isempty(index), 'Constraint %s has not been defined as response in the system', args.NameMap);
            obj.Constraints = [obj.Constraints; {name, args.NameMap, type, args.RefValue, args.Scaling, index}];
        end
    end 
end