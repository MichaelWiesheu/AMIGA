% First order optimization examples
try
    run('test_optimization/test_first_order/test_optimization_PMSM1.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_optimization_PMSM1.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_optimization/test_first_order/test_optimization_PMSM2.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_optimization_PMSM2.m', e.identifier, e.message);
    exit(1)
end

try
    run('test_optimization/test_first_order/test_optimization_PMSM3.m')
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_optimization_PMSM3.m', e.identifier, e.message);
    exit(1)
end


exit(0)
