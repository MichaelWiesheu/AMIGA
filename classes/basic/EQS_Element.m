% EQS_Element: general abstract class for elements in an equation system
%
% OUTPUT:
%
%   obj:    EQS_Element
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


classdef EQS_Element < handle
    properties
        FundamentalFrequency;                   % ground frequency for harmonic solutions (1/s)
        Name;
        NumberDOF;                              % internal number of Degrees of Freedom
        NumberDOFext = 0;                       % external number of Degrees of Freedom
        Solution = struct('Time', {[]});        % struct storing the solution
        
    end
    properties (Hidden)
        % Store the elements, whose internal DOFS are this external DOFS
        ExternalElements = struct('Element', {}, 'LocalIndices', {});
        BoundaryConditions = struct('Boundaries', {}, 'BoundaryCondition', {});
        G, H;           % Boundary Condition matrices
        R, K;           % Dependent and Independent degrees of freedom
        % Auxiliary variables for efficiency
        LinearStiffnessMatrixReduced;
        LinearMassMatrixReduced;
        LinearForceVectorReduced;
        Mlin, Klin, Flin;
    end

    methods (Abstract)
        % Equation system: M(t, y)y' + K(t, y)y + f(t, y)
        MassMatrix(obj, t, y)               % M: Mass matrix
        StiffnessMatrix(obj, t, y)          % K: Stiffness matrix
        ForceVector(obj, t, y)              % f: Right-hand side, which is not in K
        JacobianMatrix(obj, t, y)           % J: Nonlinear contributions of K and RHS
        postprocess(obj, ts, ys)
    end

    methods
        function addExternalElement(obj, element, indices, pos)
            if ~exist("indices", "var")
                indices = 1:element.NumberDOF;
            end
            if ~exist("pos", "var")
                pos = numel(obj.ExternalElements) + 1;
            end
            obj.ExternalElements(pos).Element = element;
            obj.ExternalElements(pos).LocalIndices = indices;
            obj.NumberDOFext = obj.NumberDOFext + numel(indices);
        end

        function resetBoundaryConditions(obj)
            obj.BoundaryConditions = struct('Boundaries', {}, 'BoundaryCondition', {});
            obj.G = []; obj.H = []; obj.R = []; obj.K = [];  % un-initialize if simulation was run before
        end

        function addBoundaryCondition(obj, boundaryCondition)
            for iBC = 1:numel(obj.BoundaryConditions)
                if boundaryCondition == obj.BoundaryConditions(iBC).BoundaryCondition
                    error("The Boundary Condition has already been added to the element!");
                end
            end
            pos = numel(obj.BoundaryConditions)+1;
            boundaryCondition.Name = inputname(2);
            obj.BoundaryConditions(pos).BoundaryCondition = boundaryCondition;
            obj.G = []; obj.H = []; obj.R = []; obj.K = [];  % un-initialize if simulation was run before
        end

        function Kred = StiffnessMatrixReduced(obj, t, yred)
            if ~exist("t", "var") || isempty(t)
                t = 0;
            end
            % update BC matrices and indices if needed
            obj.getBCmatrices();
            obj.getBCindices();
            if ~exist("yred", "var") || isempty(yred)
                yred = zeros(numel(obj.K), 1);
            end
            y = obj.reconstructSolution(t, yred);

            if isempty(obj.LinearStiffnessMatrixReduced)
                [Knonlin, Klin] = obj.StiffnessMatrix(t, y);
                obj.LinearStiffnessMatrixReduced = Klin(obj.K, obj.K) + Klin(obj.K, obj.R)*obj.G + obj.G'*Klin(obj.R, obj.K) + obj.G'*Klin(obj.R, obj.R)*obj.G;
            else
                Knonlin = obj.StiffnessMatrix(t, y);
            end
            Kred = obj.LinearStiffnessMatrixReduced + ...
                Knonlin(obj.K, obj.K) + Knonlin(obj.K, obj.R)*obj.G + obj.G'*Knonlin(obj.R, obj.K) + obj.G'*Knonlin(obj.R, obj.R)*obj.G;
        end

        function Mred = MassMatrixReduced(obj, t, yred)
            if ~exist("t", "var") || isempty(t)
                t = 0;
            end
            % update BC matrices and indices if needed
            obj.getBCmatrices();
            if ~exist("yred", "var") || isempty(yred)
                yred = zeros(numel(obj.K), 1);
            end
            y = obj.reconstructSolution(t, yred);

            if isempty(obj.LinearMassMatrixReduced)
                [Mnonlin, Mlin] = obj.MassMatrix(t, y);
                obj.LinearMassMatrixReduced = Mlin(obj.K, obj.K) + Mlin(obj.K, obj.R)*obj.G + obj.G'*Mlin(obj.R, obj.K) + obj.G'*Mlin(obj.R, obj.R)*obj.G;
            else
                Mnonlin = obj.MassMatrix(t, y);
            end
            Mred = obj.LinearMassMatrixReduced + ...
                Mnonlin(obj.K, obj.K) + Mnonlin(obj.K, obj.R)*obj.G + obj.G'*Mnonlin(obj.R, obj.K) + obj.G'*Mnonlin(obj.R, obj.R)*obj.G;
        end

        function Jred = JacobianMatrixReduced(obj, t, yred)
            if ~exist("t", "var") || isempty(t)
                t = 0;
            end
            % update BC matrices and indices if needed
            obj.getBCmatrices();
            if ~exist("yred", "var") || isempty(yred)
                yred = zeros(numel(obj.K), 1);
            end
            y = obj.reconstructSolution(t, yred);
            J = obj.JacobianMatrix(t, y);

            % JacobianMatrix(t, y) does not consider StiffnessMatrix from
            % product rule, reduced does
            Jred = obj.StiffnessMatrixReduced(t, yred) + ...
                J(obj.K, obj.K) + J(obj.K, obj.R)*obj.G + obj.G'*J(obj.R, obj.K) + obj.G'*J(obj.R, obj.R)*obj.G;
        end
        
        function Fred = ForceVectorReduced(obj, t, yred)
            if ~exist("t", "var") || isempty(t)
                t = 0;
            end
            % update BC matrices and indices if needed
            obj.getBCmatrices();
            if ~exist("yred", "var") || isempty(yred)
                yred = zeros(numel(obj.K), 1);
            end
            y = obj.reconstructSolution(t, yred);

            if isempty(obj.LinearForceVectorReduced)
                [Fnonlin, Flin] = obj.ForceVector(t, y);
                obj.LinearForceVectorReduced = Flin(obj.K) + obj.G'*Flin(obj.R);
            else
                Fnonlin = obj.ForceVector(t, y);
            end

            Fred = obj.LinearForceVectorReduced + Fnonlin(obj.K) + obj.G'*Fnonlin(obj.R);

            % additionaly considerations of nonzero or time varying boundary conditions
            [b, db] = obj.getBCvalues(t);
            if any(b~=0, "all")
                [Knonlin, Klin] = obj.StiffnessMatrix(t, y);
                Kmat = Knonlin + Klin;
                Fred = Fred + (Kmat(obj.K, obj.R) + obj.G'*Kmat(obj.R, obj.R))*obj.H*b;
            end
            if any(db~=0, "all")
                [Mnonlin, Mlin] = obj.MassMatrix(t, y);
                Mmat = Mnonlin + Mlin;
                Fred = Fred - obj.G'*Mmat(obj.R, obj.R)*obj.H*db;
            end
        end
        
        function [ys, ysprime] = reconstructSolution(obj, ts, yred, yredprime)
            ys = zeros(obj.NumberDOF, numel(ts));
            bs = zeros(numel(obj.R), numel(ts));
            if nargout < 2
                for ti = 1:numel(ts)
                    bs(:, ti) = obj.getBCvalues(ts(ti));
                end
                ys(obj.K, :) = yred;
                ys(obj.R, :) = obj.G*yred + obj.H*bs;
            else
            % reconstruct also derivatives
                ysprime = zeros(obj.NumberDOF, numel(ts));
                bsprime = zeros(numel(obj.R), numel(ts));
                for ti = 1:numel(ts)
                    [bs(:, ti), bsprime(:, ti)] = obj.getBCvalues(ts(ti));
                end
                ys(obj.K, :) = yred;
                ys(obj.R, :) = obj.G*yred + obj.H*bs;
                ysprime(obj.K, :) = yredprime;
                ysprime(obj.R, :) = obj.G*yredprime + obj.H*bsprime;
            end
        end

        function ysred = reduceSolution(obj, ys)
            ysred = ys(obj.K, :);
        end

        function resetLinearCache(obj)
            obj.Klin = [];
            obj.Flin = [];
            obj.Mlin = [];
            obj.LinearStiffnessMatrixReduced = [];
            obj.LinearMassMatrixReduced = [];
            obj.LinearForceVectorReduced = [];
        end

        function setFundamentalFrequency(obj, f)
            if f == 0
                f = 1e-10;
                % warning("Fundamental frequency set to 1e-10 because of undefined integration of nonlinear terms for 0");
            end
            obj.FundamentalFrequency = f;
        end

        function [G, H] = getBCmatrices(obj)
            % values were already called and initialized
            if issparse(obj.G) && issparse(obj.H)
                G = obj.G;
                H = obj.H;
                return
            end
            G = sparse(obj.NumberDOF, obj.NumberDOF);       % G = (RxK)
            H = sparse(obj.NumberDOF, obj.NumberDOF);       % H = (RxR)
            for iBC = 1:numel(obj.BoundaryConditions)
                BC = obj.BoundaryConditions(iBC).BoundaryCondition;
                [G_iel, H_iel] = BC.getBCmatrices();
                [localDofsR, localDofsK] = BC.getBCindices();
                G(localDofsR, localDofsK) = G(localDofsR, localDofsK) + G_iel;
                H(localDofsR, localDofsR) = H(localDofsR, localDofsR) + H_iel;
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
            % empty BC, so all indices will be kept
            if isempty(obj.BoundaryConditions)
                dofsR = zeros(0, 1);
                dofsK = reshape(1:obj.NumberDOF, obj.NumberDOF, 1);
                obj.R = dofsR;
                obj.K = dofsK;
                return
            end
            % otherwise: collect all indices which will be removed
            dofsR = [];
            for iBC = 1:numel(obj.BoundaryConditions)
                BC = obj.BoundaryConditions(iBC).BoundaryCondition;
                localDofsR = BC.getBCindices();
                dofsR = reshape(union(dofsR, localDofsR), 1, []);
            end
            dofsK = setdiff((1:obj.NumberDOF), dofsR);

            obj.R = dofsR;
            obj.K = dofsK;
            assert(numel(dofsR) == numel(unique(dofsR)))
            assert(numel(dofsK) == numel(unique(dofsK)))
            assert(numel(dofsK)+numel(dofsR) == obj.NumberDOF);
        end

        function [b, db] = getBCvalues(obj, t)
            b = sparse(obj.NumberDOF, 1);
            db = sparse(obj.NumberDOF, 1);
            for iBC = 1:numel(obj.BoundaryConditions)
                BC = obj.BoundaryConditions(iBC).BoundaryCondition;
                localDofsR = BC.getBCindices();
                [b_iel, db_iel] = BC.getBCvalues(t);
                b(localDofsR) = b(localDofsR) + b_iel;
                db(localDofsR) = db(localDofsR) + db_iel;
            end
            dofsR = obj.getBCindices();
            b = b(dofsR, 1);
            db = db(dofsR, 1);
        end

        function Fhat = getHarmonicBalanceFunction(obj, yhat, args)
            arguments
                obj;
                yhat; % Ndof x (nCos + nSin)
                args.HarmonicsCos = 1;
                args.HarmonicsSin = 1;
                args.NumberSamples = 20;
            end
            assert(~isempty(obj.FundamentalFrequency), "Use the setFundamentalFrequency function on system or element level before you solve harmonically");
            f0 = obj.FundamentalFrequency;
            T = 1/f0;
            tp = linspace(0, T, args.NumberSamples+1);
            tp = tp(1:end-1);

            nCos = numel(args.HarmonicsCos);
            nSin = numel(args.HarmonicsSin);
            kCos = reshape(args.HarmonicsCos, 1, []);
            kSin = reshape(args.HarmonicsSin, 1, []);
            % manually define number of dofs, as materials do not have internal/external dofs
            nDOF = size(yhat, 1);

            % Initialize matrices, save linear ones for efficiency
            if isempty(obj.Mlin)
                [~, obj.Mlin] = obj.MassMatrix(0, zeros(nDOF, 1));
            end
            if isempty(obj.Klin)
                [~, obj.Klin] = obj.StiffnessMatrix(0, zeros(nDOF, 1));
            end
            if isempty(obj.Flin)
                [~, obj.Flin] = obj.ForceVector(0, zeros(nDOF, 1));
            end

            % indices for cos/sin coefficients
            ind_ak = reshape(1:nDOF*nCos, nDOF, nCos);
            ind_bk = reshape(nDOF*nCos+(1:nDOF*nSin), nDOF, nSin);

            % solution at evaluation points in time
            y_tp = reshape(sum(yhat.*[cospi(2/T*kCos.*reshape(tp, 1, 1, [])), sinpi(2/T*kSin.*reshape(tp, 1, 1, []))], 2), nDOF, numel(tp));

            % evaluation of nonlinear state equation for sample points
            mytimer("HB:f_nonlin_tp", "start")
            f_nonlin_tp = zeros(size(y_tp));
            for itp = 1:args.NumberSamples
                t = tp(itp);
                y = y_tp(:, itp);
                Knonlin = obj.StiffnessMatrix(t, y);
                Fnonlin = obj.ForceVector(t, y);
                % boundary conditions
                f_nonlin_tp(:, itp) = Knonlin*y + Fnonlin;
            end
            mytimer("HB:f_nonlin_tp", "stop")

            % fourier coefficients for cos terms
            mytimer("HB:alpha", "start")
            alpha_k = zeros(nDOF, nCos);
            for iCos = 1:nCos
                k = args.HarmonicsCos(iCos);
                % linear contributions
                alpha_k(:, iCos) = obj.Klin*yhat(ind_ak(:, iCos));
                if k == 0
                    % times 2 for compatibility with 2/T for higher harmonics (2*alpha0 = 0 in equation system)
                    alpha_k(:, iCos) = 2*alpha_k(:, iCos) + 2*obj.Flin;  
                end
                % nonlinear contributions
                alpha_k(:, iCos) = alpha_k(:, iCos) + 2/args.NumberSamples*sum(f_nonlin_tp.*cospi(2*k*f0*tp), 2);
            end
            mytimer("HB:alpha", "stop")
            
            % fourier coefficients for sin terms
            mytimer("HB:beta", "start")
            beta_k = zeros(nDOF, nSin);
            for iSin = 1:nSin
                k = args.HarmonicsSin(iSin);
                % linear contributions
                beta_k(:, iSin) = obj.Klin*yhat(ind_bk(:, iSin));
                % nonlinear contributions
                beta_k(:, iSin) = beta_k(:, iSin) + 2/args.NumberSamples*sum(f_nonlin_tp.*sinpi(2*k*f0*tp), 2);
            end
            mytimer("HB:beta", "stop")

            mytimer("HB:residuum:cos", "start")
            %%% generate residuum
            Fhat = zeros(nDOF*(nCos+nSin), 1);
            [~, commonIndCos, commonIndSin] = intersect(args.HarmonicsCos, args.HarmonicsSin);
            % contributions cos terms
            for iCos = 1:nCos
                k = args.HarmonicsCos(iCos);
                if any(iCos == commonIndCos)
                    sinPosition = commonIndSin(find(iCos == commonIndCos, 1, "first"));
                    bk = yhat(ind_bk(:, sinPosition));
                else
                    bk = zeros(nDOF, 1);
                end
                Fhat(ind_ak(:, iCos)) = 2*pi*f0*obj.Mlin*bk*k + alpha_k(:, iCos);
            end
            mytimer("HB:residuum:cos", "stop")

            % contributions sin terms
            mytimer("HB:residuum:sin", "start")
            for iSin = 1:nSin
                k = args.HarmonicsSin(iSin);
                if any(iSin == commonIndSin)
                    cosPosition = commonIndCos(find(iSin == commonIndSin, 1, "first"));
                    ak = yhat(ind_ak(:, cosPosition));
                else
                    ak = zeros(nDOF, 1);
                end
                Fhat(ind_bk(:, iSin)) = 2*pi*f0*obj.Mlin*ak*k - beta_k(:, iSin);
            end
            mytimer("HB:residuum:sin", "stop")
        end

        % Only nonlinear Jacobian part!
        function varargout = getHarmonicBalanceJacobian(obj, yhat, args)
            arguments
                obj;
                yhat;
                args.HarmonicsCos = 1;
                args.HarmonicsSin = 1;
                args.NumberSamples = 20;
            end
            assert(~isempty(obj.FundamentalFrequency), "Use the setFundamentalFrequency function on system or element level before you solve harmonically");
            f0 = obj.FundamentalFrequency;
            T = 1/f0;
            tp = linspace(0, T, args.NumberSamples+1);
            tp = tp(1:end-1);

            nCos = numel(args.HarmonicsCos);
            nSin = numel(args.HarmonicsSin);
            kCos = reshape(args.HarmonicsCos, 1, []);
            kSin = reshape(args.HarmonicsSin, 1, []);
            % manually define number of dofs, as materials do not have internal/external dofs
            nDOF = size(yhat, 1);

            % Initialize matrices, save linear ones for efficiency
            if isempty(obj.Mlin)
                [~, obj.Mlin] = obj.MassMatrix(0, zeros(nDOF, 1));
            end
            if isempty(obj.Klin)
                [~, obj.Klin] = obj.StiffnessMatrix(0, zeros(nDOF, 1));
            end
            if isempty(obj.Flin)
                [~, obj.Flin] = obj.ForceVector(0, zeros(nDOF, 1));
            end

            % indices for cos/sin coefficients
            ind_ak = reshape(1:nDOF*nCos, nDOF, nCos);
            ind_bk = reshape(nDOF*nCos+(1:nDOF*nSin), nDOF, nSin);
            [~, commonIndCos, commonIndSin] = intersect(args.HarmonicsCos, args.HarmonicsSin);

            % solution at evaluation points in time
            y_tp = reshape(sum(yhat.*[cospi(2/T*kCos.*reshape(tp, 1, 1, [])), sinpi(2/T*kSin.*reshape(tp, 1, 1, []))], 2), nDOF, numel(tp));

            % Jacobian
            rows = cell(0, 1);
            cols = cell(0, 1);
            vals = cell(0, 1);
            % Jacobian (I): contributions from linear stiffness matrix
            [rwsKlin, clsKlin, valsKlin] = find(obj.Klin);
            for iCos = 1:nCos
                rows{end+1, 1} = ind_ak(rwsKlin, iCos);
                cols{end+1, 1} = ind_ak(clsKlin, iCos);
                vals{end+1, 1} = valsKlin;
                if args.HarmonicsCos(iCos) == 0
                    % times 2 for compatibility with 2/T for higher harmonics (2*alpha0 = 0 in equation system)
                    vals{end, 1} = vals{end, 1}*2;
                end
            end
            for iSin = 1:nSin
                rows{end+1, 1} = ind_bk(rwsKlin, iSin);
                cols{end+1, 1} = ind_bk(clsKlin, iSin);
                vals{end+1, 1} = -valsKlin;
            end
            % Jacobian (II): contributions from nonlinearities
            for itp = 1:args.NumberSamples
                t = tp(itp);
                y = y_tp(:, itp);
                mytimer("HB:getJac", "start")
                J_nonlin = obj.StiffnessMatrix(t, y) + obj.JacobianMatrix(t, y);
                [rwsJ, clsJ, valsJ] = find(J_nonlin);
                mytimer("HB:getJac", "stop")
                mytimer("HB:forLoops", "start")
                % for efficiency: check if nonlinearities occur at the same indices
                if itp == 1
                    rwsJ1 = rwsJ;
                    clsJ1 = clsJ;
                    helpInd = numel(rows) + reshape(1:(nCos+nSin)^2, nCos+nSin, nCos+nSin)';
                end
                % for efficiency: check if nonlinearities occur at the same indices
                if (itp>1) &&(numel(rwsJ) == numel(rwsJ1)) && (numel(clsJ) == numel(clsJ1)) && all(rwsJ==rwsJ1) && all(clsJ==clsJ1)
                    for iCos = 1:nCos
                        k1 = args.HarmonicsCos(iCos);
                        for iCos2 = 1:nCos
                            k2 = args.HarmonicsCos(iCos2);
                            vals{helpInd(iCos, iCos2)} = vals{helpInd(iCos, iCos2)} + 2/args.NumberSamples*valsJ*cospi(2*f0*k1*t)*cospi(2*f0*k2*t);
                        end
                        for iSin2 = 1:nSin
                            k2 = args.HarmonicsSin(iSin2);
                            vals{helpInd(iCos, nCos+iSin2)} = vals{helpInd(iCos, nCos+iSin2)} + 2/args.NumberSamples*valsJ*cospi(2*f0*k1*t)*sinpi(2*f0*k2*t);
                        end
                    end
                    for iSin = 1:nSin
                        k1 = args.HarmonicsSin(iSin);
                        for iCos2 = 1:nCos
                            k2 = args.HarmonicsCos(iCos2);
                            vals{helpInd(nCos+iSin, iCos2)} = vals{helpInd(nCos+iSin, iCos2)} - 2/args.NumberSamples*valsJ*sinpi(2*f0*k1*t)*cospi(2*f0*k2*t);
                        end
                        for iSin2 = 1:nSin
                            k2 = args.HarmonicsSin(iSin2);
                            vals{helpInd(nCos+iSin, nCos+iSin2)} = vals{helpInd(nCos+iSin, nCos+iSin2)} - 2/args.NumberSamples*valsJ*sinpi(2*f0*k1*t)*sinpi(2*f0*k2*t);
                        end
                    end
                else    % otherwise generate new indices if it is different compared to before
                    for iCos = 1:nCos
                        k1 = args.HarmonicsCos(iCos);
                        for iCos2 = 1:nCos
                            k2 = args.HarmonicsCos(iCos2);
                            rows{end+1, 1} = ind_ak(rwsJ, iCos);
                            cols{end+1, 1} = ind_ak(clsJ, iCos2);
                            vals{end+1, 1} = 2/args.NumberSamples*valsJ*cospi(2*f0*k1*t)*cospi(2*f0*k2*t);
                        end
                        for iSin2 = 1:nSin
                            k2 = args.HarmonicsSin(iSin2);
                            rows{end+1, 1} = ind_ak(rwsJ, iCos);
                            cols{end+1, 1} = ind_bk(clsJ, iSin2);
                            vals{end+1, 1} = 2/args.NumberSamples*valsJ*cospi(2*f0*k1*t)*sinpi(2*f0*k2*t); 
                        end
                    end
                    for iSin = 1:nSin
                        k1 = args.HarmonicsSin(iSin);
                        for iCos2 = 1:nCos
                            k2 = args.HarmonicsCos(iCos2);
                            rows{end+1, 1} = ind_bk(rwsJ, iSin);
                            cols{end+1, 1} = ind_ak(clsJ, iCos2);
                            vals{end+1, 1} = - 2/args.NumberSamples*valsJ*sinpi(2*f0*k1*t)*cospi(2*f0*k2*t);
                        end
                        for iSin2 = 1:nSin
                            k2 = args.HarmonicsSin(iSin2);
                            rows{end+1, 1} = ind_bk(rwsJ, iSin);
                            cols{end+1, 1} = ind_bk(clsJ, iSin2);
                            vals{end+1, 1} = - 2/args.NumberSamples*valsJ*sinpi(2*f0*k1*t)*sinpi(2*f0*k2*t);
                        end
                    end
                end
                mytimer("HB:forLoops", "stop")
            end
            % Jacobian (III): contributions from mass matrix
            [rwsM, clsM, valsM] = find(obj.Mlin);
            for iHarm = 1:numel(commonIndCos)
                k1 = args.HarmonicsSin(commonIndSin(iHarm));
                k2 = args.HarmonicsCos(commonIndCos(iHarm));
                assert(k1==k2);
                iSin = commonIndSin(iHarm);
                iCos = commonIndCos(iHarm);
                rows{end+1, 1} = ind_ak(rwsM, iCos);
                cols{end+1, 1} = ind_bk(clsM, iSin);
                vals{end+1, 1} = 2*pi*f0*valsM*k1;

                rows{end+1, 1} = ind_bk(rwsM, iSin);
                cols{end+1, 1} = ind_ak(clsM, iCos);
                vals{end+1, 1} = 2*pi*f0*valsM*k1;
            end

            if nargout == 1
                varargout{1} = sparse(cell2mat(rows), cell2mat(cols), cell2mat(vals), nDOF*(nCos+nSin), nDOF*(nCos+nSin));
            elseif nargout == 3
                varargout{1} = cell2mat(rows);
                varargout{2} = cell2mat(cols);
                varargout{3} = cell2mat(vals);
            end
        end
    end
end
