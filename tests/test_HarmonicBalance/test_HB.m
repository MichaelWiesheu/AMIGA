try 
    run("test_HarmonicBalance1.m")
catch
    disp('An error has been found in test_HarmonicBalance1')
    exit(1)
end

try 
    run("test_HarmonicBalance2.m")
catch
    disp('An error has been found in test_HarmonicBalance2')
    exit(1)
end

try 
    run("test_HarmonicBalance3.m")
catch
    disp('An error has been found in test_HarmonicBalance3')
    exit(1)
end

exit(0)