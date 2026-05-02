try 
    run("test_fourier1.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_fourier1.m', e.identifier, e.message);
    exit(1)
end

try 
    run("test_fourier2.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_fourier2.m', e.identifier, e.message);
    exit(1)
end

try 
    run("test_magnet_nonlin1.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_magnet_nonlin1.m', e.identifier, e.message);
    exit(1)
end

try 
    run("test_magnet_nonlin2.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_magnet_nonlin2.m', e.identifier, e.message);
    exit(1)
end

try 
    run("test_bertotti.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_bertotti.m', e.identifier, e.message);
    exit(1)
end

try 
    run("test_thermal_nonlin.m")
catch e
    fprintf('Error when executing file %s. \n Identifier: %s \n Message: %s. \n', 'test_thermal_nonlin.m', e.identifier, e.message);
    exit(1)
end

exit(0)