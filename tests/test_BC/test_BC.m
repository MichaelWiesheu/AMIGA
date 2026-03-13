% Dirichlet
try
    run('test_dirichlet.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s', 'test_dirichlet.m', e.identifier, e.message);
    exit(1)
end

% Floating
try
    run('test_floating.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s', 'test_floating.m', e.identifier, e.message);
    exit(1)
end

% Robin
try
    run('test_robin.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s', 'test_robin.m', e.identifier, e.message);
    exit(1)
end

exit(0)