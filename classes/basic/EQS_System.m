% EQS_System: general abstract class for an equation system with predefined solvers
%
% OUTPUT:
%
%   obj:    EQS_System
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


classdef  EQS_System < EQS_Element
    properties
        Elements;
        TimeSolution;
        tSpan;
    end

    methods
        function obj = EQS_System()
            obj.NumberDOF = 0;
            obj.resetElements();
        end

        function resetElements(obj)
            obj.Elements = struct('Element', {}, 'Indices', {}, 'IndicesExt', {}, 'IndicesInt', {});
        end

        function addElement(obj, element)
            arguments
                obj 
                element EQS_Element;
            end

            if obj.checkElementAdded(element)
                error('EQS_System: This element has already been added to the system!');
            end
            pos = numel(obj.Elements) + 1;
            obj.Elements(pos).Element = element;

            obj.Elements(pos).IndicesInt = obj.NumberDOF + (1:element.NumberDOF);
            obj.Elements(pos).IndicesExt = obj.getExternalDOFs(element);
            obj.Elements(pos).Indices = [obj.Elements(pos).IndicesExt, obj.Elements(pos).IndicesInt];

            obj.NumberDOF = obj.NumberDOF + element.NumberDOF;
        end

        function [y0, Jac] = solveStatic(obj, t, y0, args)
            arguments
                obj 
                t (1, 1) double = 0;
                y0 (:, 1) double = zeros(obj.NumberDOF, 1);
                args.Verbose (1, 1) logical = true;
                args.NewtonMaxIter = 50;
                args.LinesearchMaxIter = 10;
                args.NewtonTolerance = 1e-8;
            end
            if numel(y0) ~= obj.NumberDOF
                error("Give an initial condition of the size of number of DOFs");
            end
            mytimer("Newton", "start");
            % Initialize matrices, save linear ones for efficiency
            obj.getBCmatrices();
            y0 = obj.reconstructSolution(t, y0(obj.K)); % fix any BC inconcistencies
            if isempty(obj.Klin)
                [~, obj.Klin] = obj.StiffnessMatrix(t, y0);
            end
            if isempty(obj.Flin)
                [~, obj.Flin] = obj.ForceVector(t, y0);
            end
            % Init
            K = obj.StiffnessMatrix(t, y0) + obj.Klin;
            f = obj.ForceVector(t, y0) + obj.Flin;
            % Apply boundary conditions
            b = obj.getBCvalues(t);
            Kred = K(obj.K, obj.K) + K(obj.K, obj.R)*obj.G + obj.G'*K(obj.R, obj.K) + obj.G'*K(obj.R, obj.R)*obj.G;
            fred = f(obj.K) + obj.G'*f(obj.R) + (K(obj.K, obj.R) + obj.G'*K(obj.R, obj.R))*obj.H*b;% - obj.G'*M(obj.R,obj.R)*obj.H*db;
            y0red = y0(obj.K);
            res = Kred*y0red + fred;
            rnorm = sqrt(res'*res);
            for iNewton = 1:args.NewtonMaxIter
                mytimer("Newton-Jacobian", "start");
                J = obj.JacobianMatrix(t, y0);
                Jac = Kred + J(obj.K, obj.K) + J(obj.K, obj.R)*obj.G + obj.G'*J(obj.R, obj.K) + obj.G'*J(obj.R, obj.R)*obj.G;
                mytimer("Newton-Jacobian", "stop");
                mytimer("Newton-Solve", "start")
                w = -Jac\res;    %search direction
                mytimer("Newton-Solve", "stop")

                for iLinesearch = 0:args.LinesearchMaxIter
                    tau = 0.5^iLinesearch;
                    y1red = y0red + tau*w;
                    % reconstruct
                    y1 = obj.reconstructSolution(t, y1red);
                    % Update system
                    mytimer("Newton-Res", "start");
                    K1 = obj.StiffnessMatrix(t, y1) + obj.Klin;
                    f1 = obj.ForceVector(t, y1) + obj.Flin;
                    % Apply boundary conditions
                    Kred1 = K1(obj.K, obj.K) + K1(obj.K, obj.R)*obj.G + obj.G'*K1(obj.R, obj.K) + obj.G'*K1(obj.R, obj.R)*obj.G;
                    fred1 = f1(obj.K) + obj.G'*f1(obj.R) + (K1(obj.K, obj.R) + obj.G'*K1(obj.R, obj.R))*obj.H*b;% - obj.G'*M(obj.R,obj.R)*obj.H*db;
                    % check residual
                    res1 = Kred1*y1red + fred1;
                    rnorm1 = sqrt(res1'*res1);
                    mytimer("Newton-Res", "stop");
                    if rnorm1<rnorm || rnorm1 < args.NewtonTolerance
                        Kred = Kred1;
                        res = res1;
                        rnorm = rnorm1;
                        y0 = y1;
                        y0red = y0(obj.K);
                        if args.Verbose
                            disp(['NewtonIter: ' 9 num2str(iNewton) 9 'Residual: ' 9 num2str(rnorm1) 9 'Linesearch ' num2str(iLinesearch)]);
                        end
                        break;
                    end
                end
                if iLinesearch == args.LinesearchMaxIter
                    Kred = Kred1;
                    res = res1;
                    rnorm = rnorm1;
                    y0 = y1;
                    y0red = y0(obj.K);
                    if args.Verbose
                        disp(['NewtonIter: ' 9 num2str(iNewton) 9 'Residual: ' 9 num2str(rnorm1) 9 'Linesearch max value ' num2str(iLinesearch)]);
                    end
                end
                if rnorm1 < args.NewtonTolerance
                    break
                end
            end
            y0 = obj.reconstructSolution(t, y0red);
            obj.postprocess(t, y0, zeros(size(y0)));
            mytimer("Newton", "stop");
        end

        function solveTransient(obj, tSpan, y0, solver, options)
            arguments
                obj 
                tSpan (1, 2) double;
                y0 (:, 1) double = zeros(obj.NumberDOF, 1);
                solver = @ode15s;
                options struct = struct();
            end
            if isempty(y0)
                y0 = zeros(obj.NumberDOF, 1);
            end
            if isempty(solver)
               solver = @ode15s; 
            end
            if numel(y0) ~= obj.NumberDOF
                error("Give an initial condition of the size of number of DOFs");
            end
            obj.getBCmatrices();
            y0 = y0(obj.K);

            M = obj.MassMatrixReduced(tSpan(1)); % assume constant mass matrix

            standardOptions = odeset('InitialStep', 1e-3, 'RelTol', 1e-3, 'AbsTol', 1e-6, 'Jacobian', @(t_, y_) -obj.JacobianMatrixReduced(t_, y_), ...
                'Mass', M, 'MStateDependence', 'none', 'MassSingular', 'yes', 'Stats', 'on',  'OutputFcn', @(t_, y_, f_) obj.standardOutput(t_, y_, f_));
            standardOptions.("System") = obj;

            % Overwrite or extend the standard options
            field_names = fieldnames (options);
            for iopts  = 1:numel (field_names)
                if ~ isempty(options.(field_names{iopts}))
                    standardOptions.(field_names{iopts}) = options.(field_names{iopts});
                end
            end
            obj.tSpan = tSpan;
            % Matlab style is M*y_dot = f(y,t), so negative for compatibility to F = M*y_dot + K*y + b = 0
            obj.TimeSolution = solver(@(t, y) -obj.solverFunction(t, y), tSpan, y0, standardOptions);
            
            if strcmp(obj.TimeSolution.solver, 'odeIE') || strcmp(obj.TimeSolution.solver, 'odeTR') || strcmp(obj.TimeSolution.solver, 'odeMID')
                yred = obj.TimeSolution.y;
                % TBD consistent derivative information for self written solvers
                yredprime = gradient(obj.TimeSolution.y)./gradient(obj.TimeSolution.x);
            else
                [yred, yredprime] = deval(obj.TimeSolution, obj.TimeSolution.x);
            end

            [y, yprime] = obj.reconstructSolution(obj.TimeSolution.x, yred, yredprime);
            obj.postprocess(obj.TimeSolution.x, y, yprime);
        end
        
        function stop = standardOutput(obj, t, y, flag)
            stop = false;
            switch flag
                case 'init'
                    progressbar('Starting Integration: ')
                case 'done'
                    progressbar('finished')
                otherwise
                    progressbar((t-obj.tSpan(1))/(obj.tSpan(end)-obj.tSpan(1)));
            end
        end

        function Fhat = getHarmonicBalanceFunction(obj, yhat, args)
            arguments
                obj;
                yhat = []; % Ndof x (nCos + nSin)
                args.HarmonicsCos = 1;
                args.HarmonicsSin = 1;
                args.NumberSamples = 20;
            end
            argsCell = namedargs2cell(args);
            nCos = numel(args.HarmonicsCos);
            nSin = numel(args.HarmonicsSin);
            if isempty(yhat)
                yhat = zeros(obj.NumberDOF, nCos+nSin);
            end

            Fhat = zeros(obj.NumberDOF*(nCos+nSin), 1);

            allInds = reshape(1:obj.NumberDOF*(nSin+nCos), [obj.NumberDOF, nSin+nCos]);
            
            for iEl = 1:numel(obj.Elements)
                ind_iel = obj.Elements(iEl).Indices;
                yhat_iel = yhat(ind_iel, :);
                Fhat_iel = obj.Elements(iEl).Element.getHarmonicBalanceFunction(yhat_iel, argsCell{:});
                flat_ind = reshape(allInds(ind_iel, :), [], 1);
                Fhat(flat_ind) = Fhat(flat_ind) + Fhat_iel;
            end
        end

        function varargout = getHarmonicBalanceJacobian(obj, yhat, args)
            arguments
                obj;
                yhat = [];
                args.HarmonicsCos = 1;
                args.HarmonicsSin = 1;
                args.NumberSamples = 20;
            end
            argsCell = namedargs2cell(args);
            nCos = numel(args.HarmonicsCos);
            nSin = numel(args.HarmonicsSin);
            if isempty(yhat)
                yhat = zeros(obj.NumberDOF, nCos+nSin);
            end

            rows = cell(numel(obj.Elements), 1);
            cols = cell(numel(obj.Elements), 1);
            vals = cell(numel(obj.Elements), 1);
            for iEl = 1:numel(obj.Elements)
                ind_iel = obj.Elements(iEl).Indices;
                % indices for all harmonics of harmonic balance
                ind_iel_HB = reshape(ind_iel' + obj.NumberDOF*(0:nCos+nSin-1), [], 1);
                yhat_iel = yhat(ind_iel, :);
                [rows_iel, cols_iel, vals_iel] = obj.Elements(iEl).Element.getHarmonicBalanceJacobian(yhat_iel, argsCell{:});
                
                rows{iEl} = ind_iel_HB(rows_iel);
                cols{iEl} = ind_iel_HB(cols_iel);
                vals{iEl} = vals_iel;
            end
            if nargout == 1
                varargout{1} = sparse(cell2mat(rows), cell2mat(cols), cell2mat(vals), obj.NumberDOF*(nCos+nSin), obj.NumberDOF*(nCos+nSin));
            elseif nargout == 3
                varargout{1} = cell2mat(rows);
                varargout{2} = cell2mat(cols);
                varargout{3} = cell2mat(vals);
            end
        end

        % Implementation similar to P. Deuflhard: Newton Methods for Nonlinear Problems (2004) pp. 344-347
        % assumption: constant and time invariant mass matrix
        function y1hat = solveHarmonic(obj, y0hat, args)
            arguments
                obj;
                y0hat = [];
                args.HarmonicsCos = 1;
                args.HarmonicsSin = 1;
                args.NumberSamples = 20;
                args.Verbose (1, 1) logical = true;
                args.NumberPostprocessPeriods = 1;
                args.NumberPostprocessSamples = 20;
                args.NewtonMaxIter = 50;
                args.LinesearchMaxIter = 10;
                args.NewtonTolerance = 1e-8;
            end
            assert(numel(unique(args.HarmonicsCos)) == numel(args.HarmonicsCos), 'Your cos harmonics are not unique!')
            assert(numel(unique(args.HarmonicsSin)) == numel(args.HarmonicsSin), 'Your sin harmonics are not unique!')
            if args.NumberPostprocessSamples == 20 && args.NumberSamples > 20
                args.NumberPostprocessSamples = args.NumberSamples; % increase also by default for refined evaluation
            end
            if numel(args.HarmonicsCos) + numel(args.HarmonicsSin) >= args.NumberSamples
                error('EQS_System:solveHarmonic: NumberSamples must be larger than the number of sin/cos modes you include!')
            end
            mytimer("HB", "start");
            nCos = numel(args.HarmonicsCos);
            nSin = numel(args.HarmonicsSin);
            nHarm = nCos+nSin;
            
            [G, H] = obj.getBCmatrices();
            nK = numel(obj.K);
            nR = numel(obj.R);
            % extend boundary condition matrices to all harmonics
            K_HB = reshape(reshape(obj.K, [], 1) + (0:nHarm-1)*obj.NumberDOF, [] ,1);
            R_HB = reshape(reshape(obj.R, [], 1) + (0:nHarm-1)*obj.NumberDOF, [] ,1);
            [rowsG, colsG, valsG] = find(G);
            allRowsG = reshape(reshape(rowsG, [], 1) + (0:nHarm-1)*nR, [] ,1);
            allColsG = reshape(reshape(colsG, [], 1) + (0:nHarm-1)*nK, [] ,1);
            allValsG = repmat(reshape(valsG, [], 1), nHarm, 1);
            G_HB = sparse(allRowsG, allColsG, allValsG, nR*nHarm, nK*nHarm);
            % consistent
            if isempty(y0hat)
                y0hat_red = zeros(numel(obj.K)*nHarm, 1);
            else
                assert(all(size(y0hat) == [obj.NumberDOF, nHarm]), 'The size of initial guess must be nDOF x nharm');
                y0hat_red = reshape(y0hat(obj.K, :), [], 1);
            end
            y0hat = zeros(obj.NumberDOF*nHarm, 1);
            y0hat(K_HB) = y0hat_red;
            bhat = obj.getHarmonicBalanceBoundaryTerms("HarmonicsCos", args.HarmonicsCos, "HarmonicsSin", args.HarmonicsSin, "NumberSamples", args.NumberSamples);
            y0hat(R_HB) = G_HB* y0hat_red + bhat;
            y0hat = reshape(y0hat, obj.NumberDOF, nHarm);
            mytimer("HB:F", "start");
            F = obj.getHarmonicBalanceFunction(y0hat, "HarmonicsCos", args.HarmonicsCos, "HarmonicsSin", args.HarmonicsSin, "NumberSamples", args.NumberSamples);
            mytimer("HB:F", "stop");
            % apply boundary conditions
            mytimer("HB:F_BC", "start");
            res = F(K_HB) + G_HB'*F(R_HB);
            mytimer("HB:F_BC", "stop");

            rnorm = sqrt(res'*res);

            for iNewton = 1:args.NewtonMaxIter
                mytimer("HB:J", "start");
                Jac = obj.getHarmonicBalanceJacobian(y0hat, "HarmonicsCos", args.HarmonicsCos, "HarmonicsSin", args.HarmonicsSin, "NumberSamples", args.NumberSamples);
                mytimer("HB:J", "stop");
                mytimer("HB:J_BC", "start");
                Jred = Jac(K_HB, K_HB) + Jac(K_HB, R_HB)*G_HB + G_HB'*Jac(R_HB, K_HB) + G_HB'*Jac(R_HB, R_HB)*G_HB;
                mytimer("HB:J_BC", "stop");

                mytimer("HB:Solve", "start");
                w = Jred\res;
                mytimer("HB:Solve", "stop");

                for iLinesearch = 0:args.LinesearchMaxIter
                    tau = 0.5^iLinesearch;
                    y0hat_red = reshape(y0hat(obj.K, :), [], 1);

                    y1hat_red = y0hat_red - tau*w;
                    % reconstruct full dofs
                    y1hat = zeros(obj.NumberDOF*nHarm, 1);
                    y1hat(K_HB) = y1hat_red;
                    y1hat(R_HB) = G_HB* y1hat_red + bhat; 
                    y1hat = reshape(y1hat, obj.NumberDOF, nHarm);

                    mytimer("HB:F1", "start");
                    F1 = obj.getHarmonicBalanceFunction(y1hat, "HarmonicsCos", args.HarmonicsCos, "HarmonicsSin", args.HarmonicsSin, "NumberSamples", args.NumberSamples);
                    % apply boundary conditions
                    res1 = F1(K_HB) + G_HB'*F1(R_HB);
                    mytimer("HB:F1", "stop");

                    rnorm1 = sqrt(res1'*res1);

                    if rnorm1<rnorm || rnorm1 < args.NewtonTolerance
                        res = res1;
                        rnorm = rnorm1;
                        y0hat = y1hat;
                        if args.Verbose
                            fprintf('NewtonIter: %i \t Residual: %.4g \t Linesearch %i \n', iNewton, rnorm1, iLinesearch);
                        end
                        break;
                    end
                end
                
                if iLinesearch == args.LinesearchMaxIter
                    res = res1;
                    rnorm = rnorm1;
                    y0hat = y1hat;
                    if args.Verbose
                        fprintf('NewtonIter: %i \t Residual: %.4g \t Linesearch %i \n', iNewton, rnorm1, iLinesearch);
                    end
                end
                if rnorm1 < args.NewtonTolerance
                    break
                end 
            end

            obj.postprocessHarmonic(y1hat, "HarmonicsCos", args.HarmonicsCos, "HarmonicsSin", args.HarmonicsSin, ...
                "NumberPeriods", args.NumberPostprocessPeriods, "NumberPeriodSamples", args.NumberPostprocessSamples);

            mytimer("HB", "stop");
        end

        function bhat = getHarmonicBalanceBoundaryTerms(obj, args)
            arguments
                obj;
                args.HarmonicsCos = 1;
                args.HarmonicsSin = 1;
                args.NumberSamples = 20;
            end 
            [~, H] = obj.getBCmatrices();
            % assume homogeneous BC if the fundamental has not been set on the top system level
            if isempty(obj.FundamentalFrequency)
                bhat = zeros(numel(obj.R)*(numel(args.HarmonicsCos)+numel(args.HarmonicsSin)), 1);
                return
            end

            f0 = obj.FundamentalFrequency;
            T = 1/f0;
            tp = linspace(0, T, args.NumberSamples+1);
            tp = tp(1:end-1);

            nCos = numel(args.HarmonicsCos);
            nSin = numel(args.HarmonicsSin);

            nDOF = numel(obj.R);
            b_tp = zeros(nDOF, numel(tp));
            for itp = 1:args.NumberSamples
                t = tp(itp);
                bt = obj.getBCvalues(t);
                b_tp(:, itp) = bt;
            end

            alpha_k = zeros(nDOF, nCos);
            for iCos = 1:nCos
                k = args.HarmonicsCos(iCos);
                alpha_k(:, iCos) = H * 2/args.NumberSamples*sum(b_tp.*cospi(2*k*f0*tp), 2);
                if k == 0
                   alpha_k(:, iCos) = alpha_k(:, iCos)/2;
                end
            end
           
            beta_k = zeros(nDOF, nSin);
            for iSin = 1:nSin
                k = args.HarmonicsSin(iSin);
                beta_k(:, iSin) = H * 2/args.NumberSamples*sum(b_tp.*sinpi(2*k*f0*tp), 2);
            end
            bhat = [reshape(alpha_k, [], 1); reshape(beta_k, [], 1)];
        end
        
        function res = solverFunction(obj, t, yred)
            Kred = obj.StiffnessMatrixReduced(t, yred);
            Fred = obj.ForceVectorReduced(t, yred);
            
            res = Kred*yred + Fred;
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            arguments
                obj 
                t = 0;
                y = zeros(obj.NumberDOF, 1);
            end
            if nargout == 1
                % Mnonlin = sparse(obj.NumberDOF, obj.NumberDOF);
                rows = cell(numel(obj.Elements), 1);
                cols = cell(numel(obj.Elements), 1);
                vals = cell(numel(obj.Elements), 1);
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    y_iel = y(ind_iel);
                    Mnonlin_iel = obj.Elements(iEl).Element.MassMatrix(t, y_iel);
                    % Mnonlin(ind_iel, ind_iel) = Mnonlin(ind_iel, ind_iel) + Mnonlin_iel;
                    [r, c, v] = find(Mnonlin_iel);
                    rows{iEl} = reshape(ind_iel(r), [], 1);
                    cols{iEl} = reshape(ind_iel(c), [], 1);
                    vals{iEl} = reshape(v, [], 1);
                end
                Mnonlin = sparse(cell2mat(rows), cell2mat(cols), cell2mat(vals), obj.NumberDOF, obj.NumberDOF);
            else
                % Mnonlin = sparse(obj.NumberDOF, obj.NumberDOF);
                % Mlin = sparse(obj.NumberDOF, obj.NumberDOF);
                rowsLin = cell(numel(obj.Elements), 1);
                colsLin = cell(numel(obj.Elements), 1);
                valsLin = cell(numel(obj.Elements), 1);
                rowsNonlin = cell(numel(obj.Elements), 1);
                colsNonlin = cell(numel(obj.Elements), 1);
                valsNonlin = cell(numel(obj.Elements), 1);
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    y_iel = y(ind_iel);
                    [Mnonlin_iel, Mlin_iel] = obj.Elements(iEl).Element.MassMatrix(t, y_iel);
                    % Mnonlin(ind_iel, ind_iel) = Mnonlin(ind_iel, ind_iel) + Mnonlin_iel;
                    % Mlin(ind_iel, ind_iel) = Mlin(ind_iel, ind_iel) + Mlin_iel;
                    [rNL, cNL, vNL] = find(Mnonlin_iel);
                    rowsNonlin{iEl} = reshape(ind_iel(rNL), [], 1);
                    colsNonlin{iEl} = reshape(ind_iel(cNL), [], 1);
                    valsNonlin{iEl} = reshape(vNL, [], 1);
                    [rL, cL, vL] = find(Mlin_iel);
                    rowsLin{iEl} = reshape(ind_iel(rL), [], 1);
                    colsLin{iEl} = reshape(ind_iel(cL), [], 1);
                    valsLin{iEl} = reshape(vL, [], 1);
                end
                Mlin = sparse(cell2mat(rowsLin), cell2mat(colsLin), cell2mat(valsLin), obj.NumberDOF, obj.NumberDOF);
                Mnonlin = sparse(cell2mat(rowsNonlin), cell2mat(colsNonlin), cell2mat(valsNonlin), obj.NumberDOF, obj.NumberDOF);
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            arguments
                obj 
                t = 0;
                y = zeros(obj.NumberDOF, 1);
            end
            if nargout == 1
                % Knonlin = sparse(obj.NumberDOF, obj.NumberDOF);
                rows = cell(numel(obj.Elements), 1);
                cols = cell(numel(obj.Elements), 1);
                vals = cell(numel(obj.Elements), 1);
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    y_iel = y(ind_iel);
                    Knonlin_iel = obj.Elements(iEl).Element.StiffnessMatrix(t, y_iel);
                    % Knonlin(ind_iel, ind_iel) = Knonlin(ind_iel, ind_iel) + Knonlin_iel;
                    [r, c, v] = find(Knonlin_iel);
                    rows{iEl} = reshape(ind_iel(r), [], 1);
                    cols{iEl} = reshape(ind_iel(c), [], 1);
                    vals{iEl} = reshape(v, [], 1);
                end
                Knonlin = sparse(cell2mat(rows), cell2mat(cols), cell2mat(vals), obj.NumberDOF, obj.NumberDOF);
            else
                rowsLin = cell(numel(obj.Elements), 1);
                colsLin = cell(numel(obj.Elements), 1);
                valsLin = cell(numel(obj.Elements), 1);
                rowsNonlin = cell(numel(obj.Elements), 1);
                colsNonlin = cell(numel(obj.Elements), 1);
                valsNonlin = cell(numel(obj.Elements), 1);
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    y_iel = y(ind_iel);
                    [Knonlin_iel, Klin_iel] = obj.Elements(iEl).Element.StiffnessMatrix(t, y_iel);
                    % Knonlin(ind_iel, ind_iel) = Knonlin(ind_iel, ind_iel) + Knonlin_iel;
                    % Klin(ind_iel, ind_iel) = Klin(ind_iel, ind_iel) + Klin_iel;
                    [rNL, cNL, vNL] = find(Knonlin_iel);
                    rowsNonlin{iEl} = reshape(ind_iel(rNL), [], 1);
                    colsNonlin{iEl} = reshape(ind_iel(cNL), [], 1);
                    valsNonlin{iEl} = reshape(vNL, [], 1);
                    [rL, cL, vL] = find(Klin_iel);
                    rowsLin{iEl} = reshape(ind_iel(rL), [], 1);
                    colsLin{iEl} = reshape(ind_iel(cL), [], 1);
                    valsLin{iEl} = reshape(vL, [], 1);
                end
                Klin = sparse(cell2mat(rowsLin), cell2mat(colsLin), cell2mat(valsLin), obj.NumberDOF, obj.NumberDOF);
                Knonlin = sparse(cell2mat(rowsNonlin), cell2mat(colsNonlin), cell2mat(valsNonlin), obj.NumberDOF, obj.NumberDOF);
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            arguments
                obj 
                t = 0;
                y = zeros(obj.NumberDOF, 1);
            end
            if nargout == 1
                Fnonlin = zeros(obj.NumberDOF, 1);
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    y_iel = y(ind_iel);
                    Fnonlin_iel = obj.Elements(iEl).Element.ForceVector(t, y_iel);
                    Fnonlin(ind_iel) = Fnonlin(ind_iel) + Fnonlin_iel;
                end
            else
                Fnonlin = zeros(obj.NumberDOF, 1);
                Flin = zeros(obj.NumberDOF, 1);
                for iEl = 1:numel(obj.Elements)
                    ind_iel = obj.Elements(iEl).Indices;
                    y_iel = y(ind_iel);
                    [Fnonlin_iel, Flin_iel] = obj.Elements(iEl).Element.ForceVector(t, y_iel);
                    Fnonlin(ind_iel) = Fnonlin(ind_iel) + Fnonlin_iel;
                    Flin(ind_iel) = Flin(ind_iel) + Flin_iel;
                end
            end
        end

        function J = JacobianMatrix(obj, t, y)
            arguments
                obj 
                t = 0;
                y = zeros(obj.NumberDOF, 1);
            end
            % J = sparse(obj.NumberDOF, obj.NumberDOF);
            rows = cell(numel(obj.Elements), 1);
            cols = cell(numel(obj.Elements), 1);
            vals = cell(numel(obj.Elements), 1);
            for iEl = 1:numel(obj.Elements)
                ind_iel = obj.Elements(iEl).Indices;
                y_iel = y(ind_iel);
                J_iel = obj.Elements(iEl).Element.JacobianMatrix(t, y_iel);
                [r, c, v] = find(J_iel);
                % J(ind_iel, ind_iel) = J(ind_iel, ind_iel) + J_iel;
                rows{iEl} = reshape(ind_iel(r), [], 1);
                cols{iEl} = reshape(ind_iel(c), [], 1);
                vals{iEl} = reshape(v, [], 1);
            end
            J = sparse(cell2mat(rows), cell2mat(cols), cell2mat(vals), obj.NumberDOF, obj.NumberDOF);
        end

        % set fundamental frequency for all elements for harmonic solution
        function setFundamentalFrequency(obj, f)
            obj.FundamentalFrequency = f;
            for iEl = 1:numel(obj.Elements)
                obj.Elements(iEl).Element.setFundamentalFrequency(f);
            end
        end

        function [G, H] = getBCmatrices(obj)
            % values were already called and initialized
            if issparse(obj.G) && issparse(obj.H)
                G = obj.G;
                H = obj.H;
                return
            end
            G = sparse(obj.NumberDOF, obj.NumberDOF);    % G = (RxK)
            H = sparse(obj.NumberDOF, obj.NumberDOF);    % H = (RxR)
            for iEl = 1:numel(obj.Elements)
                checkEl = obj.Elements(iEl).Element;
                [G_iel, H_iel] = checkEl.getBCmatrices();
                [localDofsR, localDofsK] = checkEl.getBCindices();
                globalDofsR = obj.Elements(iEl).IndicesInt(localDofsR);
                globalDofsK = obj.Elements(iEl).IndicesInt(localDofsK);
                G(globalDofsR, globalDofsK) = G(globalDofsR, globalDofsK) + G_iel;
                H(globalDofsR, globalDofsR) = H(globalDofsR, globalDofsR) + H_iel;
            end
            [dofsR, dofsK] = obj.getBCindices();
            G = G(dofsR, dofsK);
            H = H(dofsR, dofsR);
            obj.G = G;
            obj.H = H;
        end

        function [dofsR, dofsK] = getBCindices(obj)
            % values were already called and initialized
            if ~isempty(obj.K) || ~isempty(obj.R)
                dofsR = obj.R;
                dofsK = obj.K;
                return
            end
            % otherwise: go through elements and collect BC indices
            dofsR = [];
            dofsK = [];
            for iEl = 1:numel(obj.Elements)
                checkEl = obj.Elements(iEl).Element;
                globalDofs = obj.Elements(iEl).IndicesInt;
                [localDofsR, localDofsK] = checkEl.getBCindices();
                globalDofsR = globalDofs(localDofsR);
                globalDofsK = globalDofs(localDofsK);
                dofsR = [dofsR, globalDofsR];
                dofsK = [dofsK, globalDofsK];
            end
            if isempty(dofsR)
                dofsR = zeros(0,1); % fix if there are no BC
            end
            obj.R = dofsR;
            obj.K = dofsK;
            assert(numel(dofsR) == numel(unique(dofsR)))
            assert(numel(dofsK) == numel(unique(dofsK)))
        end

        function [b, db] = getBCvalues(obj, t)
            b = sparse(obj.NumberDOF, 1);
            db = sparse(obj.NumberDOF, 1);
            for iEl = 1:numel(obj.Elements)
                checkEl = obj.Elements(iEl).Element;
                [b_iel, db_iel] = checkEl.getBCvalues(t);
                localDofsR = checkEl.getBCindices();
                globalDofsR = obj.Elements(iEl).IndicesInt(localDofsR);
                b(globalDofsR) = b(globalDofsR) + b_iel;
                db(globalDofsR) = db(globalDofsR) + db_iel;
            end
            dofsR = obj.getBCindices();
            b = b(dofsR, 1);
            db = db(dofsR, 1);
        end
        
        function resetLinearCache(obj)
            obj.Klin = [];
            obj.Flin = [];
            obj.Mlin = [];
            obj.LinearStiffnessMatrixReduced = [];
            obj.LinearMassMatrixReduced = [];
            obj.LinearForceVectorReduced = [];
            for iEl = 1:numel(obj.Elements)
                obj.Elements(iEl).Element.resetLinearCache();
            end
        end

        function extDofs = getExternalDOFs(obj, element)
            extDofs = [];
            for iElExt = 1:numel(element.ExternalElements)
                extEl = element.ExternalElements(iElExt).Element;
                extInd = element.ExternalElements(iElExt).LocalIndices;
                extDofs_iel = obj.getIndices(extEl, extInd);
                if isscalar(extDofs_iel) && extDofs_iel == -1
                    error('EQS_System:ElementNotYetAdded', 'The external element %s is not found. Add it first to the system.', element.Name);
                end
                extDofs = [extDofs, extDofs_iel];
            end
            assert(all(extDofs == unique(extDofs, 'stable')));
        end

        function isAdded = checkElementAdded(obj, element)
            isAdded = false;
            for iEl = 1:numel(obj.Elements)
                checkEl = obj.Elements(iEl).Element;
                if checkEl == element
                    isAdded = true;
                end
                if isa(checkEl, "EQS_System")
                    isAdded = checkEl.checkElementAdded(element) || isAdded;
                end
            end
        end

        function elementIndices = getIndices(obj, element, localIndices)
            if ~exist("localIndices", "var")
                localIndices = 1:element.NumberDOF;
            end
            elementIndices = -1;
            for iEl = 1:numel(obj.Elements)
                checkEl = obj.Elements(iEl).Element;
                globalDofs = obj.Elements(iEl).IndicesInt;
                if isa(checkEl, "EQS_System")
                    if checkEl == element
                        elementIndices = globalDofs(localIndices);
                    else
                        systemIndices = checkEl.getIndices(element, localIndices);
                        if ~isscalar(systemIndices) || systemIndices~=-1
                            elementIndices = globalDofs(systemIndices);
                        end
                    end
                elseif isa(checkEl, "EQS_Element")
                    if checkEl == element
                        elementIndices = globalDofs(localIndices);
                    end
                else
                    warning("You need either a EQS_Element or EQS_System here");
                end
                if elementIndices ~= -1
                    break;
                end
            end
        end

        function redIndices = getIndicesReduced(obj, element, localIndices)
            if ~exist("localIndices", "var")
                localIndices = 1:element.NumberDOF;
            end
            [~, K] = obj.getBCindices();
            elementIndices = obj.getIndices(element, localIndices);
            [~, redIndices] = intersect(K, elementIndices);
        end

        function [maxErr, Jac_num, Jac_ana] = checkJacobian(obj, t, y0red)
            if ~exist("t", "var")
                t = 0;
            end
            [dofsR, dofsK] = obj.getBCindices();
            if ~exist("y0red", "var")
                y0red = zeros(numel(dofsK), 1);
            end
            Step = 1e-8;
            f0 = obj.solverFunction(t, y0red);
            Jac_ana = full(obj.JacobianMatrixReduced(t, y0red));
            Jac_num = zeros(size(Jac_ana));
            progressbar('testing Jac')
            for idof = 1:numel(dofsK)
                y1 = y0red;
                y1(idof) = y1(idof) + Step;
                f1 = obj.solverFunction(t, y1);
                Jac_num(:, idof) = (f1-f0)/Step;
                progressbar(idof/numel(dofsK));
            end
            progressbar('done')
            e_rel = 1e-1;
            e_abs = 1e-2;
            err = abs(Jac_num-Jac_ana)./(max(abs(Jac_ana*e_rel), e_abs*ones(size(Jac_ana))));

            [rows, cols] = find(err>1);
            ind = sub2ind(size(Jac_ana), rows, cols);
            a = Jac_ana(ind);
            b = Jac_num(ind);
            maxErr = max(err, [], 'all');
        end

        function postprocess(obj, ts, ys, ysprime)
            obj.Solution.Time = ts;
            obj.Solution.Values = ys;
            if ~exist("ysprime", "var") || isempty(ysprime)
                ysprime = gradient(ys)./gradient(reshape(ts, 1, []));
            end
            obj.Solution.ValuesDer = ysprime;
            for iEl = 1:numel(obj.Elements)
                obj.Elements(iEl).Element.postprocess(ts, ys(obj.Elements(iEl).Indices, :), ysprime(obj.Elements(iEl).Indices, :));
            end
        end

        function postprocessHarmonic(obj, yhat, args)
            arguments
                obj;
                yhat;
                args.HarmonicsCos = 1;
                args.HarmonicsSin = 1;
                args.NumberPeriods = 1;
                args.NumberPeriodSamples = 20;
            end
            assert(size(yhat, 2) == numel(args.HarmonicsCos) + numel(args.HarmonicsSin));
            cellargs = namedargs2cell(args);

            for iEl = 1:numel(obj.Elements)
                el = obj.Elements(iEl).Element;
                ind_el = obj.Elements(iEl).Indices;
                yhat_iel = yhat(ind_el, :);
                if isa(el, "EQS_System")
                    el.postprocessHarmonic(yhat_iel, cellargs{:});
                elseif isa(el, "EQS_Element")
                    T = 1/el.FundamentalFrequency;
                    ts = linspace(0, T*args.NumberPeriods, args.NumberPeriods*args.NumberPeriodSamples + 1);
                    ts(end) = [];
                    kCos = reshape(args.HarmonicsCos, 1, []);
                    kSin = reshape(args.HarmonicsSin, 1, []);
                    y_ts = reshape(sum(yhat_iel.*[cospi(2/T*kCos.*reshape(ts,1,1,[])), sinpi(2/T*kSin.*reshape(ts,1,1,[]))], 2), size(yhat_iel, 1), numel(ts));
                    y_ts_prime = reshape(sum(yhat_iel.*[-2*pi/T*kCos.*sinpi(2/T*kCos.*reshape(ts,1,1,[])), 2*pi/T*kSin.*cospi(2/T*kSin.*reshape(ts,1,1,[]))], 2), size(yhat_iel, 1), numel(ts));
                    el.postprocess(ts, y_ts, y_ts_prime);
                end
                % also store values in system, in case it has the frequency set (e.g. for regions)
                if ~isempty(obj.FundamentalFrequency)
                    T = 1/obj.FundamentalFrequency;
                    ts = linspace(0, T*args.NumberPeriods, args.NumberPeriods*args.NumberPeriodSamples + 1);
                    ts(end) = [];
                    kCos = reshape(args.HarmonicsCos, 1, []);
                    kSin = reshape(args.HarmonicsSin, 1, []);
                    obj.Solution.Time = ts;
                    obj.Solution.Values = reshape(sum(yhat.*[cospi(2/T*kCos.*reshape(ts,1,1,[])), sinpi(2/T*kSin.*reshape(ts,1,1,[]))], 2), size(yhat, 1), numel(ts));
                    obj.Solution.ValuesDer = reshape(sum(yhat.*[-2*pi/T*kCos.*sinpi(2/T*kCos.*reshape(ts,1,1,[])), 2*pi/T*kSin.*cospi(2/T*kSin.*reshape(ts,1,1,[]))], 2), size(yhat, 1), numel(ts));
                end
            end
        end
    end
end
