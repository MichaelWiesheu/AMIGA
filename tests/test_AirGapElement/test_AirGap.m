try
    run('test_AirGapElement1.m')
catch
    disp(['An error has been found in ', 'test_AirGapElement1.m'])
    exit(1)
end

try
    run('test_AirGapElement2.m')
catch
    disp(['An error has been found in ', 'test_AirGapElement2.m'])
    exit(1)
end

try
    run('test_AirGapElement3.m')
catch
    disp(['An error has been found in ', 'test_AirGapElement3.m'])
    exit(1)
end

try
    run('test_AirGapElement4.m')
catch
    disp(['An error has been found in ', 'test_AirGapElement4.m'])
    exit(1)
end

exit(0)