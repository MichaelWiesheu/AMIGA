function solODE = odeIE(func, tspan, y0, opts)
    % Default settings
    Stats = 'on';
    Verbose = 'on';
    FunctionTolerance = 1e-12;
    Step = 1e-3;
    MaxNewton = 50;
    solver='odeIE';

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

    M = opts.Mass;
    Jac = @(t, y) opts.Jacobian(t, y);

    t = tspan(1):Step:tspan(2);
    if t(end) ~= tspan(2)
        t(end+1) = tspan(2);
    end
    dTs = diff(t);

    solODE.x = t;
    solODE.y = reshape(y0, [], 1);
    funcCount = 0;
    iterations = 0;
    if ~strcmp(Verbose, 'off')
        progressbar(['Starting implicit euler: '])
    end

    for ind_tk1 = 2:numel(t)
        tk1 = t(ind_tk1);
        dT = dTs(ind_tk1-1);

        yk = solODE.y(:, ind_tk1-1);
        if isa(M, "function_handle")
            solveFun = @(yk1) M(tk1,yk1)*(yk1-yk)/dT - func(tk1, yk1);
            solveFunJac = @(yk1) M(tk1,yk1)/dT - Jac(tk1, yk1);
        else
            solveFun = @(yk1) M*(yk1-yk)/dT - func(tk1, yk1);
            solveFunJac = @(yk1) M/dT - Jac(tk1, yk1);
        end

        % solve = @(x) deal(solveFun(x), solveFunJac(x));
        solve = @(x) solverHelper(x, solveFun, solveFunJac);

        % iter-detailed
        options = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', FunctionTolerance, ...
        'SpecifyObjectiveGradient', true, MaxIterations=MaxNewton);

        [yk1, res, flag, output] = fsolve(solve, yk, options);
        
        funcCount = funcCount + output.funcCount;
        if flag <= 0
            disp(['Warning: Not converged in solver ' num2str(solver) ' at t=' num2str(tk1) ' with residual ' num2str(res'*res) ' after ' num2str(output.iterations) ' iterations']);
        end

        solODE.y(:, ind_tk1) = yk1;
        iterations = iterations + 1;
        if ~strcmp(Verbose, 'off')
            progressbar(ind_tk1/numel(t));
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

function [res, Jac] = solverHelper(x, solveFun, solveFunJac)
    res = solveFun(x);
    Jac = solveFunJac(x);
end