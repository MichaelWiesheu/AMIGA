
try
    run('test_optimization/test_first_order/test_optimization_mechanical.m')
catch
    disp(['An error has been found in ', 'test_optimization_mechanical.m'])
    exit(1)
end

exit(0);