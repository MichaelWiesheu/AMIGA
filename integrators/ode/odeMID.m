function solODE = odeMID(func, tspan, y0, opts)
    % Default settings
    Stats = 'on';
    Verbose = 'on';
    FunctionTolerance = 1e-16;
    Step = 1e-3;
    MaxNewton = 50;
    solver='odeMID';

    % Overwrite default parameter values
    if nargin == 4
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
        progressbar(['Starting midpoint integration: '])
    end

    for ind_tk1 = 2:numel(t)
        tk = t(ind_tk1-1);
        tk1 = t(ind_tk1);
        dT = dTs(ind_tk1-1);
        t05 = (tk1+tk)/2;

        yk = solODE.y(:, ind_tk1-1);
        % f0 = func(tk, yk);
        solveFun = @(yk1) M/dT*(yk1-yk) - func(t05, (yk+yk1)/2);
        solveFunJac = @(yk1) M/dT - 0.5*Jac(t05, (yk+yk1)/2);

        solve = @(y) deal(solveFun(y), solveFunJac(y));

        % iter-detailed
        opts = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', FunctionTolerance, ...
        'SpecifyObjectiveGradient', true, MaxIterations=MaxNewton);

        [yk1, res, flag, output] = fsolve(solve, yk, opts);
        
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
    solODE.solver = 'odeMID';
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