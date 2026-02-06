classdef  OPT_Manager < handle
    properties
        Scenarios;
        Parameters;
        OptimizationHistory;
        StartTime;
    end

    methods
        function obj = OPT_Manager()            
            obj.resetScenarios();
        end

        function x_opt = optimize(obj, x0, newOptions)
            if ~exist("x0", "var") || isempty(x0)
                x0norm = (obj.Parameters.Init - obj.Parameters.Min)./(obj.Parameters.Max - obj.Parameters.Min);
            else
                x0norm = (x0 - obj.Parameters.Min)./(obj.Parameters.Max - obj.Parameters.Min);
            end

            obj.OptimizationHistory = struct('iteration', {}, 'funccount', {}, 'fval', {}, 'Responses', {}, 'Objectives', {}, 'Constraints', {}, 'Parameters', {}, 'TimeElapsed', {});
            StartOptTime = string(datetime('now', 'Format', "yyyy-MM-dd-HH-mm"));
            saveDirectory = "plots/"+StartOptTime;
            mkdir(saveDirectory);
            obj.generateScenarioFolders(saveDirectory);
            
            problem.solver = 'fmincon';
            problem.objective = @(x) obj.objective(x);
            problem.nonlcon = @(x) obj.constraints(x);
            problem.x0 = x0norm;
            problem.Aeq = [];
            problem.beq = [];
            problem.ub = ones(height(obj.Parameters), 1);
            problem.lb = zeros(height(obj.Parameters), 1);
            % Standard Options, can be overwritten
            standardOptions = optimoptions(@fmincon, ... 
                'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true, ...
                'Display', 'iter-detailed', ...
                'Algorithm', 'interior-point', ...
                'MaxIterations', 500, ...
                'OutputFcn', @(x_norm, vals, state) obj.outputFunction(x_norm.*(obj.Parameters.Max-obj.Parameters.Min) + obj.Parameters.Min, vals, state), ...
                'PlotFcn', @(x_norm, vals, state) obj.plotFunction(x_norm.*(obj.Parameters.Max-obj.Parameters.Min) + obj.Parameters.Min, vals, state), ... % 'PlotFcn', @optimplotfval, ...
                'StepTolerance', 1e-8, ... 
                'OptimalityTolerance', 1e-6, ...
                'ConstraintTolerance', 1e-6, ...                
                'ScaleProblem', false, ... % scale manually (otherwise only normalized by initial value)
                'HonorBounds', false);   % do not reset design variables that are at the bounds

            % Overwrite or extend the standard options
            if exist("newOptions", "var")
                field_names = fieldnames(newOptions);
                for iNewOpts = 1:numel (field_names)
                    standardOptions.(field_names{iNewOpts}) = newOptions.(field_names{iNewOpts});
                end
            end
            problem.options = standardOptions;
            
            % start optimization
            obj.StartTime = tic();
            x_opt_norm = fmincon(problem);

            % Rescale to physical values
            x_opt = x_opt_norm.*(obj.Parameters.Max-obj.Parameters.Min) + obj.Parameters.Min;
        end

        function [f, gradf] = objective(obj, x_norm)
            if nargout == 2
                f = 0;
                gradf = zeros(height(obj.Parameters), 1);
                for iScenario = 1:numel(obj.Scenarios)
                    ind_sc = obj.Scenarios(iScenario).Indices;
                    x_sc = x_norm(ind_sc);
                    [f_sc, gradf_sc] = obj.Scenarios(iScenario).Scenario.objective(x_sc);
                    f = f + f_sc;
                    gradf(ind_sc) = gradf(ind_sc) + gradf_sc;
                end
            else
                f = 0;
                for iScenario = 1:numel(obj.Scenarios)
                    ind_sc = obj.Scenarios(iScenario).Indices;
                    x_sc = x_norm(ind_sc);
                    f_sc = obj.Scenarios(iScenario).Scenario.objective(x_sc);
                    f = f + f_sc;
                end
            end            
        end

        function [c, ceq, gradc, gradceq] = constraints(obj, x_norm)
            c = zeros(0, 1);
            ceq = zeros(0, 1);
            gradc = zeros(height(obj.Parameters), 0);
            gradceq = zeros(height(obj.Parameters), 0);
            if nargout > 2
                for iScenario = 1:numel(obj.Scenarios)
                    ind_sc = obj.Scenarios(iScenario).Indices;
                    x_sc = x_norm(ind_sc);
                    [c_sc, ceq_sc, gradc_sc, gradceq_sc] = obj.Scenarios(iScenario).Scenario.constraints(x_sc);
                    c = [c; c_sc];
                    ceq = [ceq; ceq_sc];

                    gradc_sc_allParams = zeros(height(obj.Parameters), size(gradc_sc, 2));
                    gradc_sc_allParams(ind_sc, :) = gradc_sc;
                    gradceq_sc_allParams = zeros(height(obj.Parameters), size(gradceq_sc, 2));
                    gradceq_sc_allParams(ind_sc, :) = gradceq_sc;

                    gradc = [gradc, gradc_sc_allParams];
                    gradceq = [gradceq, gradceq_sc_allParams];
                end
            else
                for iScenario = 1:numel(obj.Scenarios)
                    ind_sc = obj.Scenarios(iScenario).Indices;
                    x_sc = x_norm(ind_sc);
                    [c_sc, ceq_sc] = obj.Scenarios(iScenario).Scenario.constraints(x_sc);
                    c = [c; c_sc];
                    ceq = [ceq; ceq_sc];
                end
            end
        end

        function stop = outputFunction(obj, x, optimValues, state)
            stop = false;
            for iScenario = 1:numel(obj.Scenarios)
                ind_sc = obj.Scenarios(iScenario).Indices;
                x_sc = x(ind_sc);
                obj.Scenarios(iScenario).Scenario.outputFunction(x_sc, optimValues, state);
            end
        end

        function stop = plotFunction(obj, x, optimValues, state)
            stop = false;
            for iScenario = 1:numel(obj.Scenarios)
                ind_sc = obj.Scenarios(iScenario).Indices;
                x_sc = x(ind_sc);
                obj.Scenarios(iScenario).Scenario.plotFunction(x_sc, optimValues, state);
            end
        end

        function generateScenarioFolders(obj, path)
            for iScenario = 1:numel(obj.Scenarios)
                path_sc = path+"/Scenario"+iScenario;
                obj.Scenarios(iScenario).Scenario.generateFolders(path_sc)
                obj.Scenarios(iScenario).Scenario.StartTime = tic();
            end
        end

        % Resetting
        function resetScenarios(obj)
            obj.Scenarios = struct('Scenario', {}, 'Indices', {});
            obj.Parameters = table('Size', [0 4], 'VariableNames', {'Name', 'Init', 'Min', 'Max'}, ...
                                                  'VariableTypes', {'string', 'double', 'double', 'double'});
        end
        
        function addScenario(obj, scenario)
            arguments
                obj 
                scenario OPT_Scenario;
            end
            % merge new parameter names
            newParameters = scenario.Parameters(scenario.Parameters.Type == "design", :);
            idxNew = ~ismember(newParameters.Name, obj.Parameters.Name);
            obj.Parameters = [obj.Parameters; newParameters(idxNew, [1,5,6,7])];
            [~,indices,~] = intersect(obj.Parameters.Name, newParameters.Name, 'stable');
            pos = numel(obj.Scenarios)+1;
            obj.Scenarios(pos).Scenario = scenario;
            obj.Scenarios(pos).Indices = indices;
        end
    end 
end