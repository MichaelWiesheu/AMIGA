function solODE = odeIE_sys(func, tspan, y0red, opts)
    % Default settings
    Stats = 'on';
    Verbose = 'on';
    ErrorHints = 'on';
    FunctionTolerance = 1e-16;
    Step = 1e-3;
    MaxNewton = 10;

    % Overwrite default parameter values
    if nargin == 4
        if isfield(opts, 'dT')
            warning("Use of dT removed! Use Step instead!!!");
        end
        data_names = fieldnames (opts);
        for iopt  = 1:numel (data_names)
          eval ([data_names{iopt} '= opts.(data_names{iopt});']);
        end
    end

    t = tspan(1):Step:tspan(2);
    if t(end) ~= tspan(2)
        t(end+1) = tspan(2);
    end
    dTs = diff(t);

    solODE.x = t;
    solODE.y = zeros(numel(y0red), numel(t));
    solODE.y(:, 1) = y0red;
    funcCount = 0;
    iterations = 0;
    if ~strcmp(Verbose, 'off')
        progressbar(['Starting implicit euler: '])
    end

    t0 = t(1);
    y0 = opts.System.reconstructSolution(t0, y0red);
    if isfield(opts, "Mlin")
        Mlin = opts.Mlin;
        Mnonlin = opts.System.MassMatrix(t0, y0);
    else
        [Mnonlin, Mlin] = opts.System.MassMatrix(t0, y0);
    end
    if isfield(opts, "Klin")
        Klin = opts.Klin;
        Knonlin = opts.System.StiffnessMatrix(t0, y0);
    else
        [Knonlin, Klin] = opts.System.StiffnessMatrix(t0, y0);
    end
    if isfield(opts, "Flin")
        Flin = opts.Flin;
        Fnonlin = opts.System.ForceVector(t0, y0);
    else
        [Fnonlin, Flin] = opts.System.ForceVector(t0, y0);
    end
    
    [G, H] = opts.System.getBCmatrices();
    [R, K] = opts.System.getBCindices();
    % ONLY LINEAR MASS MATRICES FOR NOW!!
    assert(all(Mnonlin==0, "all"), "Only linear Mass matrices for now!");

    % Reduction for independent indices
    Mlinred = Mlin(K, K) + Mlin(K, R)*G + G'*Mlin(R, K) + G'*Mlin(R, R)*G;
    Klinred = Klin(K, K) + Klin(K, R)*G + G'*Klin(R, K) + G'*Klin(R, R)*G;
    Flinred = Flin(K) + G'*Flin(R);
    Mnonlinred = Mnonlin(K, K) + Mnonlin(K, R)*G + G'*Mnonlin(R, K) + G'*Mnonlin(R, R)*G;
    Knonlinred = Knonlin(K, K) + Knonlin(K, R)*G + G'*Knonlin(R, K) + G'*Knonlin(R, R)*G;
    Fnonlinred = Fnonlin(K) + G'*Fnonlin(R);
    Mred = Mlinred + Mnonlinred;
    Kred = Klinred + Knonlinred;
    Fred = Flinred + Fnonlinred;

    for ind_tk1 = 2:numel(t)
        t1 = t(ind_tk1);
        dT = dTs(ind_tk1-1);
        y0red = solODE.y(:, ind_tk1-1);
        % starting guess for next iteration is current value
        y1red = y0red;
        y1 = opts.System.reconstructSolution(t1, y1red);
        % update matrices
        Knonlin = opts.System.StiffnessMatrix(t1, y1);
        Fnonlin = opts.System.ForceVector(t1, y1);
        % Reduced System / Boundary Conditions
        Kred = Klinred + ...
            Knonlin(K, K) + Knonlin(K, R)*G + G'*Knonlin(R, K) + G'*Knonlin(R, R)*G;
        Fred = Flinred + Fnonlin(K) + G'*Fnonlin(R);
        [b, db] = opts.System.getBCvalues(t1);
        Fbc = (Klin(K, R) + Knonlin(K, R) + G'*Klin(R, R) + G'*Knonlin(R, R))*H*b ...
              + G'*Mlin(R, R)*H*db;
        % calculate residual (ydot = 0 because we start with previous step)
        res = Kred*y1red + Fred + Fbc;
        rnorm = res'*res;
        
        % Newton loop
        for iNewton = 1:MaxNewton
            % Jacobian
            y1 = opts.System.reconstructSolution(t1, y1red);
            J = opts.System.JacobianMatrix(t1, y1);
            Jred = J(K, K) + J(K, R)*G + G'*J(R, K) + G'*J(R, R)*G;
            Jac = Mred/dT + Kred + Jred;

            w = -Jac\res;    %search direction

            for iLinesearch = 0:10
                tau = 0.5^iLinesearch;
                y1redLS = y1red + tau*w;
                y1LS = opts.System.reconstructSolution(t1, y1redLS);
                
                Knonlin1 = opts.System.StiffnessMatrix(t1, y1LS);
                Fnonlin1 = opts.System.ForceVector(t1, y1LS);
                % BC
                Kred1 = Klinred + ...
                    Knonlin1(K, K) + Knonlin1(K, R)*G + G'*Knonlin1(R, K) + G'*Knonlin1(R, R)*G;
                Fred1 = Flinred + Fnonlin1(K) + G'*Fnonlin1(R);
                Fbc1 = (Klin(K, R) + Knonlin1(K, R) + G'*Klin(R, R) + G'*Knonlin1(R, R))*H*b ...
                        + G'*Mlin(R, R)*H*db;

                % check residual Implicit Euler
                res1 = (Mred/dT + Kred1)*y1redLS + Fred1 + Fbc1 - Mred/dT*y0red;
                rnorm1 = res1'*res1;
                if rnorm1 < rnorm || rnorm1 < FunctionTolerance
                    Kred = Kred1;
                    Fred = Fred1;
                    res = res1;
                    rnorm = rnorm1;
                    y1red = y1redLS;
                    % if strcmp(ErrorHints, 'on')
                    %     disp(['NewtonIter: ' 9 num2str(iNewton) 9 'Residual: ' 9 num2str(rnorm1) 9 'Linesearch ' num2str(iLinesearch)]);
                    % end
                    break;
                end
            end
            if iLinesearch == 10
                Kred = Kred1;
                Fred = Fred1;
                res = res1;
                rnorm = rnorm1;
                y1red = y1redLS;
                if strcmp(ErrorHints, 'on') 
                    disp(['NewtonIter: ' 9 num2str(iNewton) 9 'Residual: ' 9 num2str(rnorm1) 9 'Linesearch max value ' num2str(iLinesearch)]);
                end
            end
            if rnorm1 < FunctionTolerance
                break
            end
            if iNewton == MaxNewton
                disp(['NewtonIter: ' 9 num2str(iNewton) 9 'Residual: ' 9 num2str(rnorm1) 9 'Linesearch max value ' num2str(iLinesearch)]);
            end
        end
        funcCount = funcCount + iNewton;
        iterations = iterations + 1;
        
        solODE.y(:, ind_tk1) = y1red;
        
        if ~strcmp(Verbose, 'off')
            progressbar((ind_tk1-1)/(numel(t)-1));
        end
    end
    solODE.stats.nsteps = numel(t)-1;
    solODE.stats.nfevals = funcCount;
    solODE.solver = 'odeIE';
%     solODE.extdata.options = opts;
%     solODE.extdata.odefun = solveFun;
    solODE.Step = Step;
    
    if ~strcmp(Verbose, 'off')
        progressbar('done');
    end
    
    if strcmp(Stats, 'on')
        fprintf('%i steps\n', iterations);
        fprintf('%i function evaluations\n', funcCount);
    end
end