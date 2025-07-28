% Dirichlet
try
    run('test_dirichlet.m')
catch
    disp(['An error has been found in', 'test_dirichlet.m'])
    exit(1)
end

% Floating
try
    run('test_floating.m')
catch
    disp(['An error has been found in', 'test_floating.m'])
    exit(1)
end

% Robin
try
    run('test_robin.m')
catch
    disp(['An error has been found in', 'test_robin.m'])
    exit(1)
end

exit(0)