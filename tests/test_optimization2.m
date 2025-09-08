% First order optimization examples
try
    run('../tests/test_optimization/test_second_order/test_opt_PMSM2_2nd_1')
catch
    disp(['An error has been found in ', 'test_opt_PMSM2_2nd_1.m'])
    exit(1)
end
try
    run('../tests/test_optimization/test_second_order/test_opt_PMSM2_2nd_2')
catch
    disp(['An error has been found in ', 'test_opt_PMSM2_2nd_2.m'])
    exit(1)
end
try
    run('../tests/test_optimization/test_first_order/test_optimization_PMSM3')
catch
    disp(['An error has been found in ', 'test_optimization_PMSM3.m'])
    exit(1)
end