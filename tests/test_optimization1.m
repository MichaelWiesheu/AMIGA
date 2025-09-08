% First order optimization examples
try
    run('../tests/test_optimization/test_first_order/test_optimization_PMSM1')
catch
    disp(['An error has been found in ', 'test_optimization_PMSM1.m'])
    exit(1)
end
try
    run('../tests/test_optimization/test_first_order/test_optimization_PMSM2')
catch
    disp(['An error has been found in ', 'test_optimization_PMSM2.m'])
    exit(1)
end
try
    run('../tests/test_optimization/test_first_order/test_optimization_PMSM3')
catch
    disp(['An error has been found in ', 'test_optimization_PMSM3.m'])
    exit(1)
end