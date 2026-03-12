try 
    run("test_fourier1.m")
catch
    disp('An error has been found in test_fourier1')
    exit(1)
end

try 
    run("test_fourier2.m")
catch
    disp('An error has been found in test_fourier2')
    exit(1)
end

try 
    run("test_magnet_nonlin1.m")
catch
    disp('An error has been found in test_magnet_nonlin1')
    exit(1)
end

try 
    run("test_magnet_nonlin2.m")
catch
    disp('An error has been found in test_magnet_nonlin2')
    exit(1)
end

exit(0)